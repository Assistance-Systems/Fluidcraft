// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where each mesh of the case stands, for the tree and the mesh's panel: its generated mesh and
//! whether that is up to date (and why not), or the cells it will have. The same answer as the
//! `mesh.status` command, worked out on a background thread whenever what the meshes are made
//! from changes, so drawing the tree stays quick.

use crate::preflight::{OK, WARN};
use eframe::egui;
use fluidcraft::case::{Case, MeshState};
use fluidcraft_api::guard;
use fluidcraft_api::mesh::MeshStatus;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::path::Path;
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::time::{Duration, Instant};

/// What the tree shows next to a mesh.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Badge {
    /// The cells of the generated mesh ("1.24 M cells"), or the cells it will have ("about
    /// 1.2 M cells").
    pub cells: Option<String>,
    /// The count is planned, not made: drawn in grey.
    pub planned: bool,
    /// What the count is, on hover.
    pub detail: String,
    /// The generated mesh is out of date: why, on hover over a warning sign.
    pub stale: Option<String>,
    /// Being made now.
    pub making: bool,
}

/// A count to read at a glance: "128", "41.6 k", "1.24 M"; with `rough`, two digits ("42 k").
pub fn count(n: usize, rough: bool) -> String {
    let x = n as f64;
    let digits = |v: f64| if rough { if v < 10.0 { 1 } else { 0 } } else if v < 10.0 { 2 } else if v < 100.0 { 1 } else { 0 };
    if n < 10_000 {
        if rough && n >= 100 {
            let e = 10f64.powi((x.log10().floor() as i32) - 1);
            return format!("{}", ((x / e).round() * e) as usize);
        }
        n.to_string()
    } else if n < 1_000_000 {
        let v = x / 1e3;
        format!("{v:.*} k", digits(v))
    } else {
        let v = x / 1e6;
        format!("{v:.*} M", digits(v))
    }
}

impl Badge {
    pub fn of(s: &MeshStatus) -> Badge {
        let mut b = Badge::default();
        if s.generated {
            let n = |v: Option<usize>| count(v.unwrap_or(0), false);
            b.cells = Some(format!("{} cells", n(s.cells)));
            b.detail = format!("Generated mesh: {} cells, {} faces, {} points", n(s.cells), n(s.faces), n(s.points));
            if s.up_to_date {
                b.detail.push_str(". Up to date: runs use it without meshing again.");
            } else {
                let why = if s.why.is_empty() { "its settings changed".to_string() } else { s.why.join("; ") };
                b.stale = Some(format!("Out of date: {why}. The next run meshes first; Generate mesh makes it again."));
            }
        } else if let Some(n) = s.in_memory {
            b.cells = Some(format!("{} cells", count(n, false)));
            b.detail = "The mesh your last run made. It is in memory, and the next run uses it. Generate mesh keeps it with the case.".into();
        } else if let Some(n) = s.planned_cells {
            b.planned = true;
            b.cells = Some(if s.planned_exact { format!("{} cells", count(n, false)) } else { format!("about {} cells", count(n, true)) });
            b.detail = if s.made_by_run {
                "The cells it will have. The solver lays it out at the start of each run: there is nothing to generate and keep.".into()
            } else if s.planned_exact {
                "Not generated yet: the cells it will have. Generate mesh makes it and keeps it with the case.".into()
            } else {
                "Not generated yet: about the cells it will have, from its sizes. Generate mesh makes it, keeps it with the case and gives the exact count.".into()
            };
        }
        b
    }
}

/// The mesher's cell limit, in the mesh panel: "20 M cells: meshing stops above it", in the
/// warning colour with what to do when the cells planned come near it.
fn cell_limit_row(ui: &mut egui::Ui, s: &MeshStatus) {
    let (Some(limit), Some(text)) = (s.cell_limit, s.cell_limit_text.as_deref()) else { return };
    crate::app::field(ui, "Cell limit");
    let near = s.planned_cells.is_some_and(|n| n as f64 > 0.8 * limit as f64);
    let r = if near { ui.colored_label(WARN, text) } else { ui.weak(format!("{} cells: meshing stops above it", count(limit, true))) };
    r.on_hover_text("The mesher stops with an error rather than make more cells than this. A larger base size or larger refinement sizes keep a mesh under it.");
    ui.end_row();
}

/// The rows of the mesh panel about its generated mesh: its cells, faces and points (or the
/// cells it will have), whether it is up to date, and if not why, and the mesher's cell limit.
pub fn generated_rows(ui: &mut egui::Ui, g: Option<&MeshState>, s: Option<&MeshStatus>) {
    crate::app::field(ui, "Generated mesh");
    match (g, s) {
        (Some(g), _) => {
            let stored = s.and_then(|s| s.stored.clone()).unwrap_or_default();
            ui.label(format!("{} cells, {} faces, {} points", count(g.cells, false), count(g.faces, false), count(g.points, false)))
                .on_hover_text(format!("Made {} in {:.1} s. Kept in {stored}.", crate::manage::ago(g.made_at_ms), g.seconds));
        }
        (None, Some(s)) if s.made_by_run => {
            ui.weak("none: the solver lays it out at the start of each run");
        }
        (None, Some(MeshStatus { in_memory: Some(n), .. })) => {
            ui.label(format!("{} cells, made by your last run", count(*n, false)))
                .on_hover_text("It is in memory, and the next run uses it. Generate mesh keeps it with the case.");
        }
        (None, Some(s)) => {
            let planned = s.planned_cells.map(|n| if s.planned_exact { format!(" ({} cells planned)", count(n, false)) } else { format!(" (about {} cells planned)", count(n, true)) });
            ui.weak(format!("not generated yet{}: a run meshes first", planned.unwrap_or_default()));
        }
        (None, None) => {
            ui.weak("not generated yet: a run meshes first");
        }
    }
    ui.end_row();
    if g.is_some() {
        crate::app::field(ui, "Up to date");
        match s {
            Some(s) if s.up_to_date => {
                ui.colored_label(OK, "yes: runs use it without meshing again");
            }
            Some(s) => {
                let why = if s.why.is_empty() { "its settings changed".to_string() } else { s.why.join("; ") };
                ui.colored_label(WARN, format!("no: {why}")).on_hover_text("The next run meshes first; Generate mesh makes it again.");
            }
            None => {
                ui.weak("checking…");
            }
        }
        ui.end_row();
    }
    if let Some(s) = s {
        cell_limit_row(ui, s);
    }
}

/// The quality checks of a generated mesh, each with its verdict, the limit it is judged by and
/// what it means, and what the mesher warned about. `fit`: nothing that fails hinders a run.
pub fn quality(ui: &mut egui::Ui, g: &MeshState, fit: bool) {
    ui.add_space(6.0);
    ui.label(egui::RichText::new("Mesh quality").strong());
    crate::meshcheck::fit_line(ui, &g.quality, fit);
    crate::meshcheck::grid(ui, "mesh_quality", &g.quality);
    for w in &g.warnings {
        ui.colored_label(WARN, w.replace('⁺', "+"));
    }
}

/// The statuses of the case's meshes, kept up to date in the background.
#[derive(Default)]
pub struct MeshStatuses {
    /// What the statuses were worked out from.
    sig: Option<u64>,
    /// When the case was last compared with `sig`.
    looked: Option<Instant>,
    job: Option<(u64, Receiver<HashMap<String, MeshStatus>>)>,
    by_name: HashMap<String, MeshStatus>,
    /// Generated meshes (by inputs digest) a mesh scene read to show them.
    shown: std::collections::HashSet<String>,
}

impl MeshStatuses {
    /// Work the statuses out again when anything the meshes are made from changed. Cheap when
    /// nothing did: the case is compared at most a few times a second, and one check runs at a
    /// time.
    pub fn update(&mut self, case: &Case, case_file: Option<&Path>, ctx: &egui::Context) {
        if let Some((sig, rx)) = &self.job {
            match rx.try_recv() {
                Ok(m) => {
                    self.by_name = m;
                    self.sig = Some(*sig);
                    self.job = None;
                }
                Err(TryRecvError::Empty) => return,
                Err(TryRecvError::Disconnected) => {
                    // the check met a fault: not again until something changes
                    self.sig = Some(*sig);
                    self.job = None;
                }
            }
        }
        if let Some(wait) = self.looked.and_then(|t| Duration::from_millis(400).checked_sub(t.elapsed())).filter(|w| !w.is_zero()) {
            // the change this frame may show is looked at in time, also when nothing else moves
            ctx.request_repaint_after(wait);
            return;
        }
        self.looked = Some(Instant::now());
        let sig = signature(case, case_file);
        if self.sig == Some(sig) {
            return;
        }
        let (tx, rx) = channel();
        let (case, file, ctx) = (case.clone(), case_file.map(Path::to_path_buf), ctx.clone());
        let spawned = std::thread::Builder::new().name("mesh status".into()).spawn(move || {
            let all = guard::caught(|| {
                let part_box = fluidcraft_api::mesh::part_box_of(&case);
                case.meshes.iter().filter_map(|m| fluidcraft_api::mesh::status(&case, file.as_deref(), part_box, &m.name).ok().map(|s| (m.name.clone(), s))).collect()
            });
            if let Ok(all) = all {
                let _ = tx.send(all);
            }
            ctx.request_repaint();
        });
        if spawned.is_ok() {
            self.job = Some((sig, rx));
        }
    }

    /// Look again at the next update without waiting (a mesh was just made or cleared).
    pub fn refresh(&mut self) {
        self.sig = None;
        self.looked = None;
    }

    /// Whether a mesh scene may read the generated mesh `hash` to show it: once, so one that
    /// cannot be read is not tried again and again.
    pub fn try_show(&mut self, hash: &str) -> bool {
        self.shown.insert(hash.to_string())
    }

    /// Let mesh scenes read generated meshes to show them again (one was cleared, which undo
    /// can bring back).
    pub fn show_again(&mut self) {
        self.shown.clear();
    }

    /// While the worker is refreshing, withhold measurements from the
    /// previous mesh. Compare with the exact case used by the worker.
    pub fn advice(&self, s: &fluidcraft_api::Session) -> (Vec<fluidcraft::case::CaseIssue>, fluidcraft_advisor::Facts) {
        let status = self.get(&s.case.solver.mesh).filter(|st| {
            self.job.is_none() && st.up_to_date
                && self.sig == Some(signature(&s.case, s.case_path.as_deref()))
        });
        let (mut issues, facts) = s.advice_with_status(status);
        // (known by the cells, also of a mesh that is not made yet)
        issues.extend(self.get(&s.case.solver.mesh).and_then(|st| s.mesh_memory_issue(st)));
        (issues, facts)
    }

    pub fn get(&self, mesh: &str) -> Option<&MeshStatus> {
        self.by_name.get(mesh)
    }

    /// The tree's badge of every mesh.
    pub fn badges(&self) -> HashMap<String, Badge> {
        self.by_name.iter().map(|(n, s)| (n.clone(), Badge::of(s))).collect()
    }
}

/// Everything the statuses depend on, as one number: the tunnel and its parts, the setup (the
/// flow the automated mesh is sized for), the solver, the meshes with their generated meshes,
/// and the case file (where generated meshes are stored).
fn signature(case: &Case, case_file: Option<&Path>) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    serde_json::to_string(&(&case.tunnel, &case.setup, &case.solver, &case.meshes)).unwrap_or_default().hash(&mut h);
    case_file.hash(&mut h);
    h.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_read_at_a_glance() {
        assert_eq!(count(128, false), "128");
        assert_eq!(count(41_644, false), "41.6 k");
        assert_eq!(count(1_240_512, false), "1.24 M");
        assert_eq!(count(30_917, true), "31 k");
        assert_eq!(count(1_234, true), "1200");
        assert_eq!(count(2_345_678, true), "2.3 M");
        // the mesher's cell limit, as the mesh panel gives it
        assert_eq!(count(fluidcraft_mesh::octree::MAX_CELLS, true), "20 M");
    }

    #[test]
    fn a_badge_says_what_the_count_is() {
        let planned = MeshStatus { mesh: "Auto".into(), planned_cells: Some(30_917), ..Default::default() };
        let b = Badge::of(&planned);
        assert_eq!((b.cells.as_deref(), b.planned, b.stale.is_some()), (Some("about 31 k cells"), true, false));
        // the mesh a run made has a count of its own
        let b = Badge::of(&MeshStatus { in_memory: Some(29_871), ..planned.clone() });
        assert_eq!((b.cells.as_deref(), b.planned), (Some("29.9 k cells"), false));
        assert!(b.detail.contains("the next run uses it"), "{b:?}");
        let stale = MeshStatus { generated: true, cells: Some(41_644), faces: Some(130_000), points: Some(45_000), why: vec!["base size changed: 0.500 m → 0.400 m".into()], ..planned.clone() };
        let b = Badge::of(&stale);
        assert_eq!((b.cells.as_deref(), b.planned), (Some("41.6 k cells"), false));
        assert!(b.stale.unwrap().starts_with("Out of date: base size changed: 0.500 m → 0.400 m."));
        let fresh = MeshStatus { up_to_date: true, why: vec![], ..stale };
        let b = Badge::of(&fresh);
        assert!(b.stale.is_none() && b.detail.contains("Up to date"), "{b:?}");
    }
}
