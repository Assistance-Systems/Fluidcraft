// SPDX-License-Identifier: AGPL-3.0-or-later
//! Check mesh (right-click a mesh, STAR-CCM+'s Mesh Diagnostics): the mesh is made or read the
//! way a run gets it and checked on a background thread, by the same code as the `mesh.check`
//! command ([`fluidcraft_api::meshcheck::check`]), so Studio stays responsive while an automated
//! mesh is made. The answer fills the Quality section of the mesh's panel and one line of the
//! Output.

use crate::preflight::{OK, WARN};
use eframe::egui;
use fluidcraft::case::{Case, MeshCheck};
use fluidcraft_api::guard;
use serde_json::Value;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver};

/// Where the answer of a check comes.
type Answer = Receiver<Result<Value, String>>;

/// The last check of each mesh, and the one running.
#[derive(Default)]
pub struct MeshChecks {
    /// The mesh being checked, the settings it is checked with and where the answer comes.
    job: Option<(String, String, Answer)>,
    by_name: HashMap<String, Checked>,
}

/// A mesh's check: what `mesh.check` answered, and the settings the mesh had then.
struct Checked {
    key: String,
    result: Value,
}

impl MeshChecks {
    /// Check mesh `name` of `case` on a background thread; `key` stands for the settings it is
    /// made from, so a check of older settings can say so. False while another check runs.
    pub fn start(&mut self, case: &Case, case_file: Option<PathBuf>, name: &str, key: String, ctx: &egui::Context) -> bool {
        if self.job.is_some() {
            return false;
        }
        let (tx, rx) = channel();
        let (case, mesh, ctx) = (case.clone(), name.to_string(), ctx.clone());
        let spawned = std::thread::Builder::new().name("mesh check".into()).spawn(move || {
            let _ = tx.send(guard::attempt(|| fluidcraft_api::meshcheck::check(&case, case_file.as_deref(), &mesh, None, 5)));
            ctx.request_repaint();
        });
        if spawned.is_err() {
            return false;
        }
        self.job = Some((name.to_string(), key, rx));
        true
    }

    /// The mesh being checked now.
    pub fn running(&self) -> Option<&str> {
        self.job.as_ref().map(|j| j.0.as_str())
    }

    /// A check that finished: the mesh and its answer, or why it could not be checked.
    pub fn poll(&mut self) -> Option<(String, Result<Value, String>)> {
        let r = self.job.as_ref()?.2.try_recv().ok()?;
        let (name, key, _) = self.job.take()?;
        if let Ok(v) = &r {
            self.by_name.insert(name.clone(), Checked { key, result: v.clone() });
        }
        Some((name, r))
    }

    /// Whether mesh `name` has been checked (with any settings).
    pub fn has(&self, name: &str) -> bool {
        self.by_name.contains_key(name)
    }

    /// The Quality section of the mesh panel from the latest check of mesh `name`, whose
    /// settings are `key` now. True when Check again is asked for.
    pub fn section(&self, ui: &mut egui::Ui, name: &str, key: &str, can_check: bool) -> bool {
        let Some(c) = self.by_name.get(name) else { return false };
        let r = &c.result;
        let mut again = false;
        ui.add_space(6.0);
        crate::app::in_row(ui, |ui| {
            ui.label(egui::RichText::new("Quality").strong());
            if self.running() == Some(name) {
                ui.spinner();
                ui.weak("checking…");
            } else if ui.add_enabled(can_check, egui::Button::new("Check again").small()).on_hover_text("Make or read the mesh as a run would and check it again").clicked() {
                again = true;
            }
        });
        if let Some(what) = r["checked"].as_str() {
            ui.weak(format!("Checked: {what}."));
        }
        if c.key != key {
            ui.colored_label(WARN, "The mesh's settings changed since this check: Check again to see the mesh a run would use now.");
        }
        if let Some(t) = r["extents"]["text"].as_str() {
            crate::app::in_row(ui, |ui| {
                crate::app::field(ui, "Domain extents");
                ui.label(t).on_hover_text(extents_tip(&r["extents"]));
            });
        }
        let checks: Vec<MeshCheck> = serde_json::from_value(r["checks"].clone()).unwrap_or_default();
        fit_line(ui, &checks, r["fit_to_run"] == true);
        grid(ui, ("mesh_check", name), &checks);
        let patches = r["patches"].as_array().cloned().unwrap_or_default();
        if !patches.is_empty() {
            egui::CollapsingHeader::new(format!("Surfaces ({})", patches.len())).id_salt(("mesh_check_surfaces", name)).show(ui, |ui| {
                let widest = 0.4 * ui.clip_rect().width();
                egui::Grid::new(("mesh_check_patches", name)).num_columns(3).max_col_width(widest).striped(true).spacing([12.0, 2.0]).show(ui, |ui| {
                    ui.weak("Surface");
                    ui.weak("Type in the file");
                    ui.weak("Faces");
                    ui.end_row();
                    for p in &patches {
                        ui.label(p["name"].as_str().unwrap_or(""));
                        ui.label(p["type"].as_str().unwrap_or(""));
                        ui.label(crate::meshstatus::count(p["faces"].as_u64().unwrap_or(0) as usize, false));
                        ui.end_row();
                    }
                });
            });
        }
        worst_cells(ui, name, r["worst_cells"].as_array().map(Vec::as_slice).unwrap_or_default());
        for w in r["warnings"].as_array().into_iter().flatten().filter_map(|w| w.as_str()) {
            ui.colored_label(WARN, w.replace('⁺', "+"));
        }
        again
    }
}

/// The worst cells of each quality number with their centre's X, Y and Z (Fluent's Report Poor
/// Quality Elements), open when a cell fails its limit.
fn worst_cells(ui: &mut egui::Ui, name: &str, worst: &[Value]) {
    if worst.is_empty() {
        return;
    }
    let failing = worst.iter().any(|w| w["failing"].as_u64().unwrap_or(0) > 0);
    egui::CollapsingHeader::new("Worst cells").id_salt(("mesh_check_worst", name)).default_open(failing).show(ui, |ui| {
        ui.weak("Colour a mesh scene by a quality measure to see its histogram. Choose Volume change to inspect the worst pair in 3D. Show bad cells highlights cells that fail the selected limit.");
        let wide = ui.clip_rect().width();
        egui::Grid::new(("mesh_check_worst_cells", name)).num_columns(2).max_col_width(wide).striped(true).spacing([12.0, 2.0]).show(ui, |ui| {
            for w in worst {
                let quality = w["quality"].as_str().unwrap_or("");
                let n = w["failing"].as_u64().unwrap_or(0);
                for (i, c) in w["cells"].as_array().into_iter().flatten().enumerate() {
                    if i == 0 {
                        let label = if n > 0 { format!("{quality} ({} bad)", crate::meshstatus::count(n as usize, false)) } else { quality.to_string() };
                        crate::app::field(ui, &label).on_hover_text(format!("Bad: {}", w["bad_when"].as_str().unwrap_or("")));
                    } else {
                        ui.label("");
                    }
                    crate::app::in_row(ui, |ui| {
                        let text = c["text"].as_str().unwrap_or("");
                        if c["fails"] == true {
                            ui.colored_label(WARN, text);
                        } else {
                            ui.label(text);
                        }
                        if let [Some(x), Some(y), Some(z)] = ["x", "y", "z"].map(|k| c[k].as_f64()) {
                            ui.weak(format!("at {}", crate::quantity::point([x, y, z])));
                        }
                    });
                    ui.end_row();
                }
            }
        });
    });
}

/// The corners of the domain, on hover over its extents.
fn extents_tip(e: &Value) -> String {
    let corner = |k: &str| -> Option<String> {
        let v: Vec<f64> = e[k].as_array()?.iter().filter_map(|x| x.as_f64()).collect();
        Some(crate::quantity::point(v.try_into().ok()?))
    };
    match (corner("min"), corner("max")) {
        (Some(lo), Some(hi)) => format!("From {lo}\nto {hi}"),
        _ => String::new(),
    }
}

/// Before the table of checks, where some are past their limits and none of them hinders a run (`fit`): what that means.
pub fn fit_line(ui: &mut egui::Ui, checks: &[MeshCheck], fit: bool) {
    if fit && checks.iter().any(|c| !c.ok) {
        ui.horizontal_wrapped(|ui| {
            ui.colored_label(OK, "Fit to run on.");
            ui.weak("What says \"check\" lies at edges and in the thin layers at the walls, as on nearly every part.");
        });
    }
}

/// Quality checks as a table: what is checked, then its value, the verdict and the limit it is
/// judged by, which go on below in a narrow panel; what each means on hover.
pub fn grid(ui: &mut egui::Ui, id: impl std::hash::Hash + std::fmt::Debug, checks: &[MeshCheck]) {
    let wide = ui.clip_rect().width();
    egui::Grid::new(id).num_columns(2).max_col_width(wide).striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
        for c in checks {
            let hint = fluidcraft_api::mesh::check_hint(&c.field);
            let limit = if c.limit.is_empty() { fluidcraft_api::mesh::check_limit(&c.field) } else { c.limit.as_str() };
            crate::app::field(ui, &c.label);
            crate::app::in_row(ui, |ui| {
                ui.label(&c.text).on_hover_text(hint);
                if c.ok {
                    ui.colored_label(OK, "ok");
                } else {
                    ui.colored_label(WARN, "check").on_hover_text(hint);
                }
                if !limit.is_empty() {
                    ui.weak(format!("good: {limit}"));
                }
            });
            ui.end_row();
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The section under a mesh's settings, with a check of a real mesh in it.
    #[test]
    fn a_narrow_panel_shows_the_whole_of_a_check() {
        let mut s = fluidcraft_api::Session::default();
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-meshcheck-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let stl = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
        let mut run = |id: &str, p: Value| fluidcraft_api::execute(&mut s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
        run("geometry.import", serde_json::json!({"path": stl, "unit": "m"}));
        run("case.set", serde_json::json!({"speed": 10.0, "out": dir.join("out")}));
        run("solver.set", serde_json::json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
        run("case.level", serde_json::json!({"level": "draft"}));
        let result = fluidcraft_api::meshcheck::check(&s.case, None, "Automated mesh", None, 5).unwrap();
        let mut checks = MeshChecks::default();
        checks.by_name.insert("Automated mesh".into(), Checked { key: "then".into(), result });
        let past = crate::app::past_the_edge(|ui| assert!(!checks.section(ui, "Automated mesh", "now", true)));
        assert!(past.is_empty(), "{past:#?}");
        // some of its checks are past their limits, and none of them hinders a run
        let told = |checks: &MeshChecks| crate::app::texts_on(400.0, |ui| assert!(!checks.section(ui, "Automated mesh", "now", true)));
        let says = |checks: &MeshChecks, words: &str| told(checks).iter().any(|(t, _)| t.contains(words));
        assert!(says(&checks, "check") && says(&checks, "Fit to run on."), "{:?}", told(&checks));
        checks.by_name.get_mut("Automated mesh").unwrap().result["fit_to_run"] = false.into();
        assert!(!says(&checks, "Fit to run on."), "{:?}", told(&checks));
        std::fs::remove_dir_all(&dir).ok();
    }
}
