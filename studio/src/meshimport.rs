// SPDX-License-Identifier: AGPL-3.0-or-later
//! Import mesh file (the Mesh menu, the Meshes folder): a Gmsh file or an OpenFOAM folder is read on a
//! background thread to show what it holds while you pick the unit its coordinates are in
//! (STAR-CCM+'s Scale Mesh, Fluent's "Mesh Was Created In") and, for a 2D mesh, how thick it is
//! made: its cells, its domain extents in that unit and in metres, its surfaces, and a warning
//! when the size does not fit the part or the flow, with the unit that would. Import adds it
//! through `mesh.import`, so it can be undone and agents do the same. The imported mesh's panel
//! then lists its surfaces with the boundary each goes to ([`surface_table`]).

use crate::preflight::{ERR, WARN};
use eframe::egui;
use fluidcraft::case::{Case, MeshSurface, THICKNESS_2D};
use fluidcraft::parts::LengthUnit;
use fluidcraft_api::guard;
use fluidcraft_api::meshimport::Preview;
use fluidcraft_case::setup::Boundary;
use serde_json::{json, Value};
use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver};

/// The Import mesh window for one file.
pub struct ImportDialog {
    path: PathBuf,
    unit: LengthUnit,
    /// How thick a 2D mesh is made, mm.
    thickness_mm: f64,
    preview: Option<Result<Preview, String>>,
    rx: Option<Receiver<Result<Preview, String>>>,
}

/// What the window asks for.
pub enum Outcome {
    /// Still open.
    Open,
    /// Closed without importing.
    Cancel,
    /// Import: the parameters of `mesh.import`.
    Import(serde_json::Value),
}

impl ImportDialog {
    /// Open the window for mesh `path` and start reading it.
    pub fn open(path: PathBuf, ctx: &egui::Context) -> ImportDialog {
        let (tx, rx) = channel();
        let (p, ctx) = (path.clone(), ctx.clone());
        let spawned = std::thread::Builder::new().name("mesh preview".into()).spawn(move || {
            let _ = tx.send(guard::attempt(|| Preview::read(&p)));
            ctx.request_repaint();
        });
        let (preview, rx) = match spawned {
            Ok(_) => (None, Some(rx)),
            Err(e) => (Some(Err(e.to_string())), None),
        };
        ImportDialog { path, unit: LengthUnit::M, thickness_mm: THICKNESS_2D * 1e3, preview, rx }
    }

    /// Draw the window. `part_size` is the part's size along X, Y and Z (m), when there is one.
    pub fn show(&mut self, ctx: &egui::Context, case: &Case, part_size: Option<[f64; 3]>) -> Outcome {
        if let Some(r) = self.rx.as_ref().and_then(|rx| rx.try_recv().ok()) {
            self.preview = Some(r);
            self.rx = None;
        }
        let mut out = Outcome::Open;
        let mut open = true;
        let file = self.path.file_name().map_or_else(|| self.path.display().to_string(), |n| n.to_string_lossy().into_owned());
        crate::modal::window(ctx, "Import mesh").id(egui::Id::unique("import mesh window")).open(&mut open).collapsible(false).resizable(false).show(ctx, |ui| {
            egui::Grid::new("import mesh grid").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                crate::app::field(ui, "File");
                ui.label(&file).on_hover_text(self.path.display().to_string());
                ui.end_row();
                crate::app::field(ui, "Mesh unit").on_hover_text("The unit the mesh was made in: its coordinates are multiplied to give metres");
                if let Some(u) = crate::partprops::unit_buttons(ui, self.unit) {
                    self.unit = u;
                }
                ui.end_row();
                match &self.preview {
                    None => {
                        crate::app::field(ui, "Reading");
                        ui.spinner();
                        ui.end_row();
                    }
                    Some(Err(e)) => {
                        crate::app::field(ui, "Cannot be read");
                        ui.colored_label(WARN, e);
                        ui.end_row();
                    }
                    Some(Ok(p)) => {
                        if p.two_d {
                            crate::app::field(ui, "2D thickness");
                            ui.add(egui::DragValue::new(&mut self.thickness_mm).range(1e-3..=1e6).speed(0.1).suffix(" mm"))
                                .on_hover_text("A 2D mesh is made one cell this thick along Z, with empty front and back faces");
                            ui.end_row();
                        }
                        crate::app::field(ui, "Cells");
                        let n = |v: usize| crate::meshstatus::count(v, false);
                        ui.label(format!("{} cells, {} faces, {} points", n(p.cells), n(p.faces), n(p.points)));
                        ui.end_row();
                        crate::app::field(ui, "Domain extents");
                        let (lo, hi) = p.bounds(self.unit, self.thickness_mm * 1e-3);
                        ui.vertical(|ui| {
                            for (a, axis) in ["X", "Y", "Z"].iter().enumerate() {
                                let m = hi[a] - lo[a];
                                let raw = m / self.unit.metres();
                                let text = if self.unit == LengthUnit::M || (p.two_d && a == 2) {
                                    format!("{axis} {}", length(m))
                                } else {
                                    format!("{axis} {} {} = {}", short(raw), self.unit.label(), length(m))
                                };
                                ui.label(text).on_hover_text(format!("from {} to {}", length(lo[a]), length(hi[a])));
                            }
                        });
                        ui.end_row();
                        crate::app::field(ui, "Surfaces");
                        ui.vertical(|ui| {
                            for (name, kind, faces) in &p.patches {
                                ui.label(format!("{name} ({kind}, {} faces)", crate::meshstatus::count(*faces, false)));
                            }
                        });
                        ui.end_row();
                    }
                }
            });
            if let Some(Ok(p)) = &self.preview {
                let part = part_size.map(|s| ([0.0; 3], s));
                let raw = p.longest();
                for w in fluidcraft_api::meshimport::size_warnings(case, part, raw, self.unit) {
                    ui.colored_label(WARN, upper_first(&w));
                }
                if let Some(u) = fluidcraft_api::meshimport::size_warnings(case, part, raw, self.unit)
                    .first()
                    .and_then(|_| fluidcraft_api::meshimport::better_unit(part, raw, self.unit))
                {
                    if ui.button(format!("Use {}", u.label())).clicked() {
                        self.unit = u;
                    }
                }
            }
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                let ready = matches!(self.preview, Some(Ok(_)));
                if ui.add_enabled(ready, egui::Button::new("Import")).on_hover_text("Add the mesh to the case (Ctrl+Z takes it out again)").clicked() {
                    let mut params = serde_json::json!({"path": self.path, "unit": self.unit});
                    if matches!(&self.preview, Some(Ok(p)) if p.two_d) {
                        params["thickness_2d"] = serde_json::json!(format!("{} mm", self.thickness_mm));
                    }
                    out = Outcome::Import(params);
                }
                if ui.button("Cancel").clicked() {
                    out = Outcome::Cancel;
                }
            });
        });
        if !open {
            out = Outcome::Cancel;
        }
        out
    }
}

/// What the Mesh surfaces table of an imported mesh asks for.
pub enum SurfaceAsk {
    /// Run a command: `boundary.set` (another type) or `boundary.add` (a surface none takes).
    Exec(&'static str, Value),
    /// Select the tree node at this path (a boundary: "regions/<region>/<boundary>").
    Select(String),
}

/// The Mesh surfaces table of imported mesh `mesh` ("Mesh surface → Boundary"): each surface
/// with its faces, the boundary of the first region that takes it in a run (click to select it)
/// and that boundary's type, which can be changed here; a surface no boundary takes says so,
/// with "Add boundary" to give it one named after it, its type guessed from its name.
pub fn surface_table(ui: &mut egui::Ui, case: &Case, mesh: &str, surfaces: &[MeshSurface], asks: &mut Vec<SurfaceAsk>) {
    let Some(r) = case.setup.regions.get(0) else { return };
    let title = format!("Mesh surfaces ({})", surfaces.len());
    let head = egui::CollapsingHeader::new(egui::RichText::new(title).strong()).id_salt(("mesh surfaces", mesh)).default_open(true).show(ui, |ui| {
        if surfaces.is_empty() {
            ui.weak("Generate the mesh to list its surfaces.");
            return;
        }
        let parts = case.setup.surfaces();
        let choices = case.setup.boundary_choices(&r.name);
        egui::Grid::new(("mesh surface grid", mesh)).num_columns(4).striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
            for h in ["Mesh surface", "Faces", "Boundary", "Type"] {
                let r = ui.label(egui::RichText::new(h).strong());
                if let Some(t) = fluidcraft_api::glossary::lookup(h) {
                    r.on_hover_text(fluidcraft_api::glossary::tooltip(t));
                }
            }
            ui.end_row();
            for s in surfaces {
                ui.label(&s.name).on_hover_text(format!("type in the file: {}", s.kind));
                ui.label(crate::meshstatus::count(s.faces, false));
                if s.kind == "empty" {
                    ui.weak("none needed");
                    ui.weak("empty (2D)").on_hover_text("The front and back of a 2D mesh: the flow is not solved along Z");
                } else if r.joins(&s.name) {
                    ui.weak("joined");
                    ui.weak("periodic or interface").on_hover_text("A periodic pair or a mesh interface joins it to another surface");
                } else if let Some(b) = r.boundary_for(&s.name) {
                    let tip = match b.surfaces.iter().filter(|x| **x != s.name).count() {
                        0 => format!("Select boundary {}", b.name),
                        1 => format!("Select boundary {} (it also takes another surface)", b.name),
                        n => format!("Select boundary {} (it also takes {n} other surfaces)", b.name),
                    };
                    if ui.link(&b.name).on_hover_text(tip).clicked() {
                        asks.push(SurfaceAsk::Select(format!("regions/{}/{}", r.name, b.name)));
                    }
                    let now = crate::setuptree::boundary_type(b);
                    egui::ComboBox::from_id_salt(("mesh surface type", mesh, &s.name)).selected_text(now.word).show_ui(ui, |ui| {
                        for t in crate::setuptree::BOUNDARY_TYPES.iter().filter(|t| t.key != "other") {
                            let why = choices.iter().find(|c| c.value == t.key).and_then(|c| c.why_not.clone());
                            let item = ui.add_enabled(why.is_none(), egui::Button::selectable(now.key == t.key, t.label));
                            let item = match &why {
                                Some(w) => item.on_disabled_hover_text(w),
                                None => item,
                            };
                            if item.clicked() && now.key != t.key {
                                if let Some(mut kind) = crate::setuptree::kind_json(t.key, &case.setup, &r.name) {
                                    // an imported mesh's inlet takes the flow in normal to it: the mesh says which way that is
                                    if t.key == "inlet" {
                                        kind["given"] = json!("normal");
                                    }
                                    asks.push(SurfaceAsk::Exec("boundary.set", json!({"region": r.name, "name": b.name, "kind": kind})));
                                }
                            }
                        }
                    });
                } else if parts.contains(&s.name) && !s.name.starts_with("domain/") {
                    ui.weak("none");
                    ui.weak("wall (default)").on_hover_text("A part's surface no boundary takes is a no-slip wall");
                } else {
                    ui.colored_label(ERR, "none").on_hover_text("A run would stop at this surface: give it a boundary");
                    let b = Boundary::for_mesh_surface(&s.name, &s.kind, case.tunnel.speed);
                    let word = crate::setuptree::boundary_type(&b).word;
                    if ui.button("Add boundary").on_hover_text(format!("Add boundary \"{}\" ({}, from its name) for it", s.name, word.to_lowercase())).clicked() {
                        asks.push(SurfaceAsk::Exec("boundary.add", json!({"region": r.name, "boundary": b})));
                    }
                }
                ui.end_row();
            }
        });
    });
    if let Some(t) = fluidcraft_api::glossary::lookup("Mesh surface") {
        head.header_response.on_hover_text(fluidcraft_api::glossary::tooltip(t));
    }
}

/// A length to read: "36.0 m", "12.50 mm".
fn length(v: f64) -> String {
    fluidcraft_api::automesh::length(v)
}

/// A number of the file's units with a few digits: 3200, 0.41, 2.2.
fn short(v: f64) -> String {
    let s = format!("{v:.4}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s.is_empty() || s == "-" { "0".into() } else { s.to_string() }
}

fn upper_first(text: &str) -> String {
    let mut c = text.chars();
    c.next().map(|f| f.to_uppercase().chain(c).collect()).unwrap_or_default()
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::{MeshKind, MeshSpec, PolySource};
    use fluidcraft_case::setup::SetupEdit;

    fn painted_text(shapes: &[egui::epaint::ClippedShape]) -> Vec<String> {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let mut out = vec![];
        shapes.iter().for_each(|c| walk(&c.shape, &mut out));
        out
    }

    /// What the airfoil window asks for is what `mesh.airfoil` takes, and gives the mesh it says.
    #[test]
    fn the_airfoil_window_makes_the_mesh_it_shows() {
        let d = AirfoilDialog { code: "2412".into(), alpha: 4.0, around: 60, ..Default::default() };
        let mut s = fluidcraft_api::Session::default();
        let r = fluidcraft_api::execute(&mut s, "mesh.airfoil", d.params()).unwrap().json;
        assert_eq!((&r["airfoil"]["naca"], &r["airfoil"]["alpha_deg"], &r["airfoil"]["reynolds"]), (&json!("2412"), &json!(4.0), &json!(6.0e6)), "{r}");
        let wall = r["boundaries"].as_array().unwrap().iter().find(|b| b["surface"] == "wall_airfoil").unwrap();
        assert_eq!(wall["faces"], 61, "60 points, and one more for the blunt trailing edge");
    }

    #[test]
    fn the_surface_table_shows_each_surface_with_its_boundary_or_how_to_give_it_one() {
        let surface = |name: &str, kind: &str, faces: usize| MeshSurface { name: name.into(), kind: kind.into(), faces, x_extent: None };
        let surfaces = vec![surface("inlet", "patch", 12), surface("outlet", "patch", 12), surface("frontAndBack", "empty", 400)];
        let mut c = Case::default();
        let source = PolySource::File { path: "channel.msh".into(), unit: LengthUnit::M, thickness_2d: None, surfaces: surfaces.clone() };
        c.meshes.add(MeshSpec::new("Channel", MeshKind::Polyhedral { source }));
        let region = c.setup.regions.get(0).unwrap().name.clone();
        c.setup.apply(SetupEdit::AddBoundary { region, boundary: Boundary::for_mesh_surface("inlet", "patch", 1.0) }).unwrap();
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(500.0, 800.0))), ..Default::default() };
        // two passes: the first lays out, the second draws with the sizes it found
        for _ in 0..2 {
            let mut asks = vec![];
            let mut out = ctx.run_ui(input(), |ui| surface_table(ui, &c, "Channel", &surfaces, &mut asks));
            let text = painted_text(&std::mem::take(&mut out.shapes));
            out.drop_without_applying_deltas();
            assert!(!text.iter().any(|t| t.contains("widget ID")), "two widgets share an id: {text:?}");
            for t in ["Mesh surfaces (3)", "Mesh surface", "Boundary", "inlet", "Inlet", "outlet", "none", "Add boundary", "frontAndBack", "none needed", "400"] {
                assert!(text.iter().any(|x| x == t), "no \"{t}\" in {text:?}");
            }
            assert!(asks.is_empty(), "drawing alone asks for nothing");
        }
    }
}

/// The NACA airfoil window (the Meshes folder): a 2D mesh around a NACA four-digit section,
/// made by `mesh.airfoil` and taken by the finite-volume solver with the flow at its Reynolds
/// number and angle of attack.
pub struct AirfoilDialog {
    code: String,
    chord: f64,
    alpha: f64,
    reynolds: f64,
    around: usize,
    thickness_mm: f64,
}

impl Default for AirfoilDialog {
    fn default() -> Self {
        AirfoilDialog { code: "0012".into(), chord: 1.0, alpha: 0.0, reynolds: 6.0e6, around: 240, thickness_mm: THICKNESS_2D * 1e3 }
    }
}

impl AirfoilDialog {
    /// The parameters of `mesh.airfoil`.
    fn params(&self) -> Value {
        json!({"naca": self.code, "chord": self.chord, "reynolds": self.reynolds, "alpha_deg": self.alpha, "points_around": self.around, "thickness": format!("{} mm", self.thickness_mm)})
    }

    /// Draw the window; the parameters of `mesh.airfoil` when Make is pressed.
    pub fn show(&mut self, ctx: &egui::Context) -> Outcome {
        let mut out = Outcome::Open;
        let mut open = true;
        crate::modal::window(ctx, "NACA airfoil (2D)").id(egui::Id::unique("airfoil window")).open(&mut open).collapsible(false).resizable(false).show(ctx, |ui| {
            egui::Grid::new("airfoil grid").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                crate::app::field(ui, "NACA section").on_hover_text("Four digits: 0012 is symmetric and 12 % thick, 2412 has 2 % camber at 40 % of the chord");
                ui.add(egui::TextEdit::singleline(&mut self.code).desired_width(70.0));
                ui.end_row();
                crate::app::field(ui, "Chord");
                ui.add(egui::DragValue::new(&mut self.chord).range(1e-3..=1e3).speed(0.01).suffix(" m"));
                ui.end_row();
                crate::app::field(ui, "Reynolds number").on_hover_text("On the chord. The inlet speed follows from it and the fluid's viscosity; the first cell is made y+ 1");
                ui.add(egui::DragValue::new(&mut self.reynolds).range(1.0..=1e9).speed(1e4).custom_formatter(|v, _| format!("{v:.0}")));
                ui.end_row();
                crate::app::field(ui, "Angle of attack").on_hover_text("Turns the direction of the flow at the inlet; the airfoil stays along X. Another angle needs no new mesh: change it at the inlet");
                ui.add(egui::DragValue::new(&mut self.alpha).range(-30.0..=30.0).speed(0.1).suffix("°"));
                ui.end_row();
                crate::app::field(ui, "Points around").on_hover_text("How many mesh points go round the section. Twice as many make about four times the cells, and a better drag: make the mesh again with more of them to see how much the answer still changes");
                if ui.add(egui::DragValue::new(&mut self.around).range(40..=2000).speed(2.0)).changed() {
                    // as many on top as below
                    self.around = self.around.next_multiple_of(2);
                }
                ui.end_row();
                crate::app::field(ui, "2D thickness").on_hover_text("The mesh is one cell this thick along Z with empty front and back faces; the coefficients are those of the section for any thickness");
                ui.add(egui::DragValue::new(&mut self.thickness_mm).range(1e-3..=1e6).speed(0.1).suffix(" mm"));
                ui.end_row();
            });
            ui.weak("Coefficients divide by chord × thickness. Two dimensions are a section of a long wing: good for checking a profile against a reference.");
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                if ui.button("Make").on_hover_text("Add the mesh to the case (Ctrl+Z takes it out again)").clicked() {
                    out = Outcome::Import(self.params());
                }
                if ui.button("Cancel").clicked() {
                    out = Outcome::Cancel;
                }
            });
        });
        if !open {
            out = Outcome::Cancel;
        }
        out
    }
}
