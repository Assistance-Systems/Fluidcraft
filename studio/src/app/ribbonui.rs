// SPDX-License-Identifier: AGPL-3.0-or-later
//! The ribbon in the window: the Run button, the tabs and their groups (`crate::ribbon`),
//! what their buttons do, why one is grey, and the quick buttons beside the menu.

use super::{field, upper_first, Studio};
use crate::ribbon::{self, Act, Go, Tab};
use crate::ribbon_icons::Icon;
use crate::tree::{Command, NodeId};
use eframe::egui::{self, Color32, RichText};
use fluidcraft::case::{Kind, SolverMethod};

/// The node a ribbon button goes to: the first of its kind the tree has.
pub(super) fn go_target(case: &fluidcraft::case::Case, has_part: bool, go: Go) -> Option<NodeId> {
    crate::treefilter::tree_nodes(case, has_part).into_iter().map(|f| f.node).find(|n| {
        let p = n.path();
        match go {
            Go::Geometry => p.starts_with("geometry/"),
            Go::Material => p.starts_with("materials/"),
            Go::Boundaries => p.starts_with("regions/") && p.matches('/').count() == 2,
            Go::Initial => p.starts_with("physics/") && p.ends_with("/initial"),
        }
    })
}

/// What the ribbon needs to know about the case to grey its buttons.
struct Now {
    solution: crate::solution::State,
    restart: Option<(u32, u64)>,
    can_mesh: bool,
    has_run: bool,
    has_physics: bool,
    /// The lattice is refined: its runs save no restart files and cannot be continued.
    refined: bool,
}

impl Now {
    /// Why the button that asks for `act` cannot be used now.
    fn why(&self, act: &Act) -> Option<String> {
        use crate::palette::Act as Pal;
        let st = &self.solution;
        let can = !st.running && st.blocker.is_none();
        let locked = || st.running.then(|| "The set-up is locked while a run is going".to_string());
        match act {
            Act::Palette(Pal::ImportPart | Pal::ImportMesh | Pal::ClearMesh) | Act::CheckMesh => locked(),
            Act::Palette(Pal::GenerateMesh) => (st.running || !self.can_mesh).then(|| "No mesh can be made now: a run is going, a mesh is being made, or the part is missing".into()),
            Act::Palette(Pal::Initialize) => (!can || st.goes_on()).then(|| st.initialize_tip()),
            Act::Palette(Pal::Step) => (!can).then(|| st.step_tip()),
            Act::Palette(Pal::StartOver) => (!can || !st.live).then(|| "No solution to clear: Run starts from the initial conditions".into()),
            Act::Palette(Pal::ClearSolution) => (st.running || !self.has_run).then(|| "There is no solution to clear".into()),
            Act::Continue => (!can || self.restart.is_none()).then(|| self.restart_tip()),
            Act::SelectModels => (!self.has_physics).then(|| "The case has no physics continuum".into()),
            _ => None,
        }
    }

    fn restart_tip(&self) -> String {
        if self.refined {
            return "A refined lattice cannot be continued from a restart file yet (its runs save none, and the files of earlier runs are for another grid): Run starts a new run".into();
        }
        match self.restart {
            Some((run, step)) => format!("Continue run {run} from its restart file at step {step}: after a crash, or to run it for longer. The continuation is a new run."),
            None => "No restart file yet: runs save one as Autosave (Solver) says, and when they end".into(),
        }
    }
}

impl Studio {
    /// The tab shown: the one picked, else Geometry while the case still needs a part.
    fn ribbon_tab(&self) -> Tab {
        self.ribbon_tab.unwrap_or_else(|| if self.part.is_none() && self.session.missing_for_run().is_some() { Tab::Geometry } else { Tab::Solve })
    }

    pub(super) fn ribbon(&mut self, ui: &mut egui::Ui, solution: crate::solution::State) {
        let busy = self.running();
        if !busy && self.restart_hint.0.elapsed().as_secs_f64() > 3.0 {
            self.restart_hint = (std::time::Instant::now(), self.session.newest_restart());
        }
        let now = Now {
            solution,
            restart: if self.session.refined_lattice() { None } else { self.restart_hint.1 },
            can_mesh: self.can_mesh(&self.mesh_target()),
            has_run: self.session.run.is_some(),
            has_physics: self.session.case.setup.physics.iter().next().is_some(),
            refined: self.session.refined_lattice(),
        };
        let issues = self.mesh_status.advice(&self.session).0;
        let plots: Vec<String> = self.session.case.monitors.iter().map(|m| m.name.clone()).collect();
        let mut tab = self.ribbon_tab();
        let shown = tab;
        let mut asked = None;
        ui.horizontal(|ui| {
            self.workspace_picker(ui);
            ui.vertical(|ui| {
                ui.horizontal(|ui| {
                    ribbon::tabs(ui, &mut tab, &issues);
                    self.saved_state_note(ui);
                });
                egui::ScrollArea::horizontal().id_salt("ribbon_groups").show(ui, |ui| {
                    ui.horizontal(|ui| {
                        asked = ribbon::show_groups(ui, &ribbon::groups(tab, &plots), &|a| now.why(a));
                        if tab == Tab::Solve {
                            self.run_settings(ui, &now.solution);
                        }
                    });
                });
            });
        });
        if tab != shown {
            self.ribbon_tab = Some(tab);
        }
        if let Some(a) = asked {
            let ctx = ui.ctx().clone();
            self.ribbon_act(&ctx, a, now.restart);
        }
    }

    /// The workspace changes where the inspector lives, independently of split views.
    fn workspace_picker(&mut self, ui: &mut egui::Ui) {
        use crate::prefs::Workspace;
        let mode = self.prefs.workspace;
        let (rect, r) = ui.allocate_exact_size(egui::vec2(92.0, 78.0), egui::Sense::click());
        r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, format!("Workspace: {}", mode.label())));
        let v = ui.visuals();
        let hot = r.hovered() || r.has_focus();
        let accent = crate::theme::accent(v);
        let line = if hot { egui::Stroke::new(1.0, accent) } else { v.widgets.noninteractive.bg_stroke };
        let fill = if hot { v.widgets.hovered.weak_bg_fill } else { v.window_fill };
        let p = ui.painter();
        p.rect(rect, 4.0, fill, line, egui::StrokeKind::Inside);
        let icon = match mode {
            Workspace::Model => Icon::Cube,
            Workspace::Inspect => Icon::Split,
            Workspace::Focus => Icon::Single,
        };
        let centre = rect.center_top();
        crate::ribbon_icons::paint(p, egui::Rect::from_center_size(centre + egui::vec2(0.0, 21.0), egui::Vec2::splat(24.0)), icon, accent);
        p.text(centre + egui::vec2(0.0, 46.0), egui::Align2::CENTER_CENTER, format!("{}  ▾", mode.label().to_uppercase()), egui::FontId::proportional(12.0), v.text_color());
        p.text(centre + egui::vec2(0.0, 63.0), egui::Align2::CENTER_CENTER, "Workspace", egui::FontId::proportional(11.0), v.weak_text_color());
        egui::Popup::menu(&r).show(|ui| self.workspace_options(ui));
        r.on_hover_text("Choose where the browser and properties appear");
    }

    pub(super) fn workspace_options(&mut self, ui: &mut egui::Ui) {
        use crate::prefs::Workspace;
        for (mode, description) in
            [(Workspace::Model, "Browser and properties together"), (Workspace::Inspect, "Separate properties panel in wide windows"), (Workspace::Focus, "Hide both panels")]
        {
            if ui.selectable_value(&mut self.prefs.workspace, mode, format!("{}   ·   {description}", mode.label())).clicked() {
                ui.close();
            }
        }
    }

    /// Remains visible when the ribbon scrolls. Preserve the run checks and stop semantics.
    fn run_button(&mut self, ui: &mut egui::Ui, st: &crate::solution::State) {
        use crate::solution::Act as Sol;
        let (label, icon, colour, tip, act) = if st.running {
            ("Stop", Icon::Stop, Color32::from_rgb(182, 48, 54), "Stop after the current step. Run resumes from there.".to_string(), Sol::Stop)
        } else {
            ("Run", Icon::Play, crate::theme::PRIMARY, st.run_tip(), Sol::Run)
        };
        let enabled = st.running || st.blocker.is_none();
        let r = ui.add_enabled(enabled, egui::Button::new(RichText::new(format!("     {label}")).color(Color32::WHITE).strong()).min_size(egui::vec2(76.0, 24.0)).fill(colour));
        let at = r.rect.left_center() + egui::vec2(18.0, 0.0);
        let tint = if enabled { Color32::WHITE } else { Color32::WHITE.gamma_multiply(0.45) };
        crate::ribbon_icons::paint(ui.painter(), egui::Rect::from_center_size(at, egui::Vec2::splat(18.0)), icon, tint);
        if r.on_hover_text(&tip).on_disabled_hover_text(&tip).clicked() {
            self.solution_act(ui.ctx(), act);
        }
    }

    /// Solve's own fields: the Step count, the Fidelity and where the run goes.
    fn run_settings(&mut self, ui: &mut egui::Ui, st: &crate::solution::State) {
        let busy = st.running;
        ui.vertical(|ui| {
            ui.horizontal(|ui| {
                ui.label("Step runs").on_hover_text("How many iterations or time steps one press of Step runs, whatever the stopping criteria say");
                if let Some(n) = crate::solution::step_count(ui, st) {
                    self.exec_command("value.set", serde_json::json!({"node": "solvers/solver", "field": "step_size", "value": n}), false);
                }
                ui.separator();
                if let Some(a) = crate::preflight::level_and_cost(ui, &self.session, self.solver_mesh(), !busy) {
                    self.action(ui.ctx(), a);
                }
            });
            ui.horizontal(|ui| {
                field(ui, "Run on").on_hover_text("GPU or CPU. The lattice solver runs on the GPU when one is found. The finite-volume solvers (pressure-based and density-based) are automatic (the GPU when the case runs on it and has enough cells, else the CPU on as many threads as the solver's CPU threads says); pick GPU or CPU to decide yourself (STAR-CCM+: GPGPU usage; Fluent: Native GPU Solver)");
                let mut device: Option<Option<bool>> = None;
                ui.add_enabled_ui(!busy, |ui| match &self.session.case.solver.method {
                    SolverMethod::Lbm { gpu, .. } => {
                        let mut g = *gpu;
                        ui.selectable_value(&mut g, true, "GPU");
                        ui.selectable_value(&mut g, false, "CPU");
                        if g != *gpu {
                            device = Some(Some(g));
                        }
                    }
                    SolverMethod::FvRans { .. } | SolverMethod::FvDensity { .. } => {
                        use fluidcraft_case::numerics::RunDevice;
                        let set = self.session.case.solver.numerics.device;
                        let mut pick = set;
                        ui.selectable_value(&mut pick, None, "Auto").on_hover_text("The GPU when the case runs on it and has enough cells, else the CPU");
                        ui.selectable_value(&mut pick, Some(RunDevice::Gpu), "GPU");
                        ui.selectable_value(&mut pick, Some(RunDevice::Cpu), "CPU");
                        if pick != set {
                            device = Some(pick.map(|d| d == RunDevice::Gpu));
                        }
                        let n = self.session.case.solver.numerics.threads_row().value;
                        ui.weak(format!("(CPU: {n} thread{})", if n == 1 { "" } else { "s" }));
                    }
                });
                if let Some(g) = device {
                    self.set_device(g);
                }
                // the device of a run that is going (or that fell back to the CPU last time)
                let running_on = self.run.as_ref().filter(|r| !r.device.is_empty() && (r.finished.is_none() || r.device.contains("GPU not used"))).map(|r| (r.device.clone(), r.finished.is_none()));
                crate::preflight::device_chip(ui, self.run_cost().as_ref(), running_on.as_ref().map(|(d, a)| (d.as_str(), *a)));
            });
        });
    }

    /// Say that a saved state is shown instead of the run's own fields, and close it.
    fn saved_state_note(&mut self, ui: &mut egui::Ui) {
        if let Some(o) = &self.session.opened {
            ui.separator();
            let text = format!("Showing saved state: {}", o.state.of_run());
            let tip = format!("{} (read-only), from {}. Click to close it and show the run's own fields.", o.state.describe(), o.state.file.display());
            if ui.button(RichText::new(text).color(crate::preflight::warning_text(ui))).on_hover_text(tip).clicked() {
                self.session.opened = None;
                self.show_own_fields();
                self.info("closed the saved state");
            }
        } else if self.states.busy() {
            ui.separator();
            ui.spinner();
            ui.weak("opening saved state…");
        }
    }

    fn ribbon_act(&mut self, ctx: &egui::Context, a: Act, restart: Option<(u32, u64)>) {
        match a {
            Act::Palette(p) => self.palette_act(ctx, p),
            Act::Go(go) => match go_target(&self.session.case, self.part.is_some(), go) {
                Some(n) => {
                    self.show_browser();
                    self.reveal = true;
                    self.command(ctx, Command::Select(n));
                }
                None if go == Go::Geometry => self.show_geometry(),
                None => self.note("This case has no such node yet"),
            },
            Act::CheckMesh => {
                let m = self.mesh_target();
                self.command(ctx, Command::CheckMesh(m));
            }
            Act::SelectModels => {
                if let Some(name) = self.session.case.setup.physics.iter().next().map(|p| p.name.clone()) {
                    self.command(ctx, Command::Models(name));
                }
            }
            Act::FieldFunctions => self.field_functions.open = true,
            Act::Continue => self.resume(restart.map_or(crate::solution::Kept::InMemory, |r| crate::solution::Kept::OfRun(r.0)), None),
            Act::Animation => {
                let scene = match &self.selected {
                    NodeId::Obj(Kind::Scene, n) => Some(n.clone()),
                    _ => None,
                };
                self.animation.open_for(scene.as_deref());
            }
        }
    }

    /// The buttons at the right end of the menu row: search, redo, undo, save, back and forward.
    pub(super) fn quick_buttons(&mut self, ui: &mut egui::Ui, st: &crate::solution::State) {
        let compact = ui.available_width() < 670.0;
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            self.run_button(ui, st);
            ui.add_space(5.0);
            let search = crate::keys::text(ui.ctx(), crate::keys::Do::Search);
            let label = if compact { "Search".to_string() } else { format!("Search   {search}") };
            if ui.button(label).on_hover_text(format!("Find any action, tree node or word ({search})")).clicked() {
                self.palette.toggle();
            }
            ui.separator();
            if !compact && ribbon::icon_button(ui, Icon::Theme, "Switch theme", true).on_hover_text("Switch between light and dark").clicked() {
                self.palette_act(ui.ctx(), crate::palette::Act::DarkTheme);
            }
            let key = crate::keys::text(ui.ctx(), crate::keys::Do::Settings);
            if ribbon::icon_button(ui, Icon::Gear, "Settings", true).on_hover_text(format!("Settings: theme, mouse, layout, units and keys ({key})")).clicked() {
                self.settings.open_at(super::settings::Page::Appearance);
            }
            ui.separator();
            let busy = self.running();
            for redo in [true, false] {
                let (word, key, icon) = if redo { ("Redo", crate::keys::Do::Redo, Icon::Redo) } else { ("Undo", crate::keys::Do::Undo, Icon::Undo) };
                let key = crate::keys::text(ui.ctx(), key);
                let has = self.session.history.next(redo).is_some();
                let waits = busy && has && !self.session.undo_is_live(redo);
                let r = ribbon::icon_button(ui, icon, word, has && !waits);
                let s = &self.session;
                // the label only when asked for: telling a field edit's takes a look at the whole case
                let tip = |ui: &mut egui::Ui| {
                    let l = s.history.label(redo, &s.case).unwrap_or_default();
                    ui.label(if waits { format!("{word} {l}: waits until the run stops") } else { format!("{word}: {l} ({key})") });
                };
                let r = if has { r.on_hover_ui(tip) } else { r.on_hover_text(format!("Nothing to {}", word.to_lowercase())) };
                if r.clicked() && has && !waits {
                    self.undo(redo);
                }
            }
            if ribbon::icon_button(ui, Icon::Save, "Save", true).on_hover_text(format!("Save the case ({})", crate::keys::text(ui.ctx(), crate::keys::Do::Save))).clicked() {
                self.save();
            }
            ui.separator();
            let (b, f) = (crate::keys::plain(crate::keys::Do::Back), crate::keys::plain(crate::keys::Do::Forward));
            let can = self.can_go_forward();
            if ribbon::icon_button(ui, Icon::Forward, "Forward", can).on_hover_text(format!("Forward to the next selection ({f})")).clicked() && can {
                self.selection_forward();
            }
            let can = self.can_go_back();
            if ribbon::icon_button(ui, Icon::Back, "Back", can).on_hover_text(format!("Back to the previous selection ({b})")).clicked() && can {
                self.selection_back();
            }
            self.case_chip(ui);
        });
    }

    /// The case's name in the menu row, with a dot while it has unsaved changes.
    pub(super) fn case_chip(&mut self, ui: &mut egui::Ui) {
        let path = self.session.case_path.clone();
        let name = path
            .as_ref()
            .and_then(|p| p.file_stem())
            .map(|s| {
                let stem = s.to_string_lossy();
                upper_first(stem.strip_suffix(".fluidcraft").unwrap_or(&stem))
            })
            .unwrap_or_else(|| "Untitled".into());
        let text = if self.session.dirty() { format!("{name}  •") } else { name };
        let hover = path.map_or_else(|| "Not saved yet: File > Save case".to_string(), |p| p.display().to_string());
        let room = ui.available_width() - 12.0;
        if room < 42.0 {
            return;
        }
        let width = room.min(250.0);
        ui.add_space(0.5 * (room - width));
        let size = egui::vec2(width, 24.0);
        ui.allocate_ui_with_layout(size, egui::Layout::top_down(egui::Align::Center), |ui| {
            let label = RichText::new(text).color(Color32::from_rgb(38, 46, 59));
            egui::Frame::new().fill(Color32::from_rgb(245, 247, 250)).inner_margin(egui::Margin::symmetric(12, 4)).corner_radius(4).show(ui, |ui| {
                ui.set_max_width((width - 24.0).max(1.0));
                ui.add(egui::Label::new(label).truncate()).on_hover_text(hover);
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each text drawn, with its height on the screen.
    fn texts(s: &egui::Shape, out: &mut std::collections::HashMap<String, f32>) {
        match s {
            egui::Shape::Vec(v) => v.iter().for_each(|s| texts(s, out)),
            egui::Shape::Text(t) => {
                out.insert(t.galley.text().to_string(), t.pos.y);
            }
            _ => {}
        }
    }

    /// A plot's properties are two grids, one after the other: their rows must not share a place.
    #[test]
    fn the_rows_of_a_plots_properties_do_not_overlap() {
        let ctx = egui::Context::default();
        let cc = eframe::CreationContext::_new_kittest(ctx.clone());
        let mut studio = Studio::new(&cc, None);
        let mut frame = eframe::Frame::_new_kittest();
        studio.start_page = false;
        // This assertion needs the full-height inspector so all four rows are on screen.
        studio.prefs.workspace = crate::prefs::Workspace::Inspect;
        studio.selected = NodeId::obj(Kind::Monitor, "Drag coefficient monitor");
        let size = egui::vec2(1400.0, 900.0);
        let mut drawn = std::collections::HashMap::new();
        for _ in 0..5 {
            let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)), ..Default::default() };
            let out = ctx.run_ui(raw, |ui| eframe::App::ui(&mut studio, ui, &mut frame));
            drawn.clear();
            out.shapes.iter().for_each(|s| texts(&s.shape, &mut drawn));
            out.drop_without_applying_deltas();
        }
        let rows = ["Horizontal axis", "Sample every", "Start at", "Show running mean"];
        let tops: Vec<f32> = rows.iter().map(|r| *drawn.get(*r).unwrap_or_else(|| panic!("no row \"{r}\" in {:?}", drawn.keys()))).collect();
        assert!(tops.windows(2).all(|w| w[1] >= w[0] + 14.0), "{rows:?} at {tops:?}");
    }

    #[test]
    fn the_workspace_changes_the_docks_without_changing_the_selection() {
        use crate::prefs::Workspace;
        let ctx = egui::Context::default();
        let cc = eframe::CreationContext::_new_kittest(ctx.clone());
        let mut studio = Studio::new(&cc, None);
        let mut frame = eframe::Frame::_new_kittest();
        studio.start_page = false;
        let selected = studio.selected.clone();
        for (mode, width) in [(Workspace::Model, 1400.0), (Workspace::Inspect, 1400.0), (Workspace::Inspect, 900.0), (Workspace::Focus, 900.0)] {
            studio.prefs.workspace = mode;
            let mut drawn = std::collections::HashMap::new();
            for _ in 0..3 {
                let size = egui::vec2(width, 560.0);
                let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)), ..Default::default() };
                let out = ctx.run_ui(raw, |ui| eframe::App::ui(&mut studio, ui, &mut frame));
                drawn.clear();
                out.shapes.iter().for_each(|s| texts(&s.shape, &mut drawn));
                out.drop_without_applying_deltas();
            }
            assert!(drawn.contains_key("Workspace"));
            assert_eq!(drawn.contains_key("BROWSER"), mode != Workspace::Focus);
            assert_eq!(drawn.contains_key("PROPERTIES"), mode != Workspace::Focus);
            if mode != Workspace::Focus {
                if !mode.dock_right(width) {
                    assert!(drawn.contains_key("Description"));
                }
                let gap = drawn["PROPERTIES"] - drawn["BROWSER"];
                assert!(if mode.dock_right(width) { gap.abs() < 8.0 } else { gap > 60.0 });
            }
            assert_eq!(studio.selected, selected);
        }
        assert!(studio.tree_filter.pass.rows.is_empty());
        studio.selection = vec![NodeId::ReportValues, NodeId::RenderTest];
        studio.selected = NodeId::obj(Kind::Monitor, "Drag coefficient monitor");
        ctx.run_ui(Default::default(), |ui| eframe::App::ui(&mut studio, ui, &mut frame)).drop_without_applying_deltas();
        assert!(studio.selection.is_empty());
        studio.show_browser();
        assert_eq!(studio.prefs.workspace, Workspace::Model);
    }

    fn focused_studio() -> (egui::Context, Studio) {
        let ctx = egui::Context::default();
        let cc = eframe::CreationContext::_new_kittest(ctx.clone());
        let mut studio = Studio::new(&cc, None);
        studio.start_page = false;
        studio.prefs.workspace = crate::prefs::Workspace::Focus;
        (ctx, studio)
    }

    #[test]
    fn picking_keeps_focus_but_edit_and_report_links_reveal_one_object() {
        use crate::prefs::Workspace;
        let (ctx, mut studio) = focused_studio();
        let report = NodeId::obj(Kind::Report, &studio.session.case.reports.get(0).unwrap().name);
        studio.select_from_view(&ctx, report.clone());
        assert_eq!(studio.prefs.workspace, Workspace::Focus);
        assert_eq!(studio.selected, report);
        studio.reveal = false;
        studio.command(&ctx, Command::Select(report.clone()));
        assert_eq!(studio.prefs.workspace, Workspace::Model);
        assert!(studio.reveal);

        studio.prefs.workspace = Workspace::Focus;
        studio.session.case.monitors = Default::default();
        studio.selection = vec![report.clone(), NodeId::Solver];
        studio.reveal = false;
        studio.notice_act(&ctx, crate::notice::Act::Results(crate::notice::Source::Run { log_from: 0 }));
        assert_eq!(studio.prefs.workspace, Workspace::Model);
        assert_eq!(studio.selected, report);
        assert!(studio.selection.is_empty() && studio.reveal);
    }

    #[test]
    fn a_menu_paste_in_focus_consumes_the_clipboard_reply_only_once() {
        let (ctx, mut studio) = focused_studio();
        let reports = &studio.session.case.reports;
        let before = reports.len();
        let path = NodeId::obj(Kind::Report, &reports.get(0).unwrap().name).path();
        let copied = fluidcraft_api::execute(&mut studio.session, "clipboard.copy", serde_json::json!({ "paths": [path] })).unwrap();
        let clip = copied.json["clip"].as_str().unwrap().to_owned();
        studio.command(&ctx, Command::Paste(serde_json::json!({})));
        let raw = egui::RawInput { events: vec![egui::Event::Paste(clip)], ..Default::default() };
        ctx.run_ui(raw, |_| studio.shortcuts(&ctx)).drop_without_applying_deltas();
        assert!(studio.paste_into.is_none());
        assert_eq!(studio.session.case.reports.len(), before + 1);
        assert_eq!(studio.prefs.workspace, crate::prefs::Workspace::Model);
        assert!(studio.reveal);
    }

    #[test]
    fn a_view_paste_in_focus_is_handled_without_restoring_tree_shortcuts() {
        use crate::prefs::Workspace;
        let (ctx, mut studio) = focused_studio();
        let kind = fluidcraft::case::SceneKind::Field(Default::default());
        studio.session.case.scenes.add(fluidcraft::case::Scene::new("Focus test", kind));
        studio.command(&ctx, Command::PasteView("Focus test".into()));
        let top = fluidcraft_case::scene::View::Top;
        let raw = egui::RawInput { events: vec![egui::Event::Paste(serde_json::to_string(&top).unwrap())], ..Default::default() };
        ctx.run_ui(raw, |_| studio.shortcuts(&ctx)).drop_without_applying_deltas();
        assert_eq!(crate::tree::field_scene_of(&studio.session.case, "Focus test").unwrap().view, top);
        assert_eq!(studio.prefs.workspace, Workspace::Focus);

        studio.command(&ctx, Command::PasteView("Focus test".into()));
        let raw = egui::RawInput { events: vec![egui::Event::Paste("not a camera".into())], ..Default::default() };
        ctx.run_ui(raw, |_| studio.shortcuts(&ctx)).drop_without_applying_deltas();
        assert!(studio.paste_into.is_none());
        assert!(studio.log.last().unwrap().1.contains("holds no view"));
        assert_eq!(studio.prefs.workspace, Workspace::Focus);
        let raw = egui::RawInput { events: vec![egui::Event::Paste("not a node".into())], ..Default::default() };
        let before = studio.log.len();
        ctx.run_ui(raw, |_| studio.shortcuts(&ctx)).drop_without_applying_deltas();
        assert_eq!(studio.log.len(), before);
    }

    #[test]
    fn creating_a_derived_part_exposes_its_settings_in_focus() {
        let (ctx, mut studio) = focused_studio();
        studio.palette_act(&ctx, crate::palette::Act::NewDerivedPart(crate::derived_parts::NewPart::Plane));
        assert_eq!(studio.prefs.workspace, crate::prefs::Workspace::Model);
        assert!(matches!(studio.selected, NodeId::Obj(Kind::DerivedPart, _)));
        assert!(studio.reveal);
    }

    #[test]
    fn mesh_changes_are_blocked_while_the_solver_is_busy() {
        let (ctx, mut studio) = focused_studio();
        let mesh = studio.mesh_target();
        studio.begin_run();
        studio.command(&ctx, Command::GenerateMesh(mesh.clone()));
        assert!(studio.mesh_job.is_none());
        assert!(studio.log.last().unwrap().1.contains("Stop the run"));
        studio.command(&ctx, Command::CheckMesh(mesh.clone()));
        assert!(studio.log.last().unwrap().1.contains("before checking"));
        studio.command(&ctx, Command::ClearMesh(mesh));
        assert!(studio.log.last().unwrap().1.contains("before clearing"));
        studio.command(&ctx, Command::NewAirfoil);
        assert!(studio.airfoil.is_none());
    }

    /// A case that has been run shows the fields its run saved, whoever opens it, and a state of a
    /// steady run is told by its iteration: it has no time.
    #[test]
    fn a_case_an_agent_opens_shows_what_its_run_saved() {
        use serde_json::json;
        let dir = std::env::temp_dir().join(format!("fluidcraft-agent-opens-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let ok = |s: &mut fluidcraft_api::Session, c: &str, p: serde_json::Value| fluidcraft_api::execute(s, c, p).unwrap_or_else(|e| panic!("{c}: {e}")).json;
        let case = dir.join("ball.fluidcraft.toml");
        let mut s = fluidcraft_api::Session::default();
        ok(&mut s, "parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}}));
        ok(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")}));
        ok(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}}));
        ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
        ok(&mut s, "solver.use_mesh", json!({"mesh": "Block"}));
        ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
        ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}}));
        ok(&mut s, "case.save", json!({ "path": case }));
        ok(&mut s, "run.start", json!({}));
        ok(&mut s, "run.status", json!({"wait_s": 120, "until_end": true}));

        let ctx = egui::Context::default();
        let cc = eframe::CreationContext::_new_kittest(ctx.clone());
        let mut studio = Studio::new(&cc, None);
        let mut frame = eframe::Frame::_new_kittest();
        ok(&mut studio.session, "case.open", json!({ "path": case }));
        studio.agent_did(vec![fluidcraft_api::control::Done { command: "case.open".into(), error: None, touched: None, node: None }]);
        let mut window = |studio: &mut Studio| {
            let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1400.0, 900.0))), ..Default::default() };
            let out = ctx.run_ui(raw, |ui| eframe::App::ui(studio, ui, &mut frame));
            let mut drawn = std::collections::HashMap::new();
            out.shapes.iter().for_each(|s| texts(&s.shape, &mut drawn));
            out.drop_without_applying_deltas();
            drawn
        };
        // they are read on a thread of their own
        let started = std::time::Instant::now();
        while studio.field_views.fields.is_none() && started.elapsed().as_secs() < 30 {
            window(&mut studio);
            std::thread::sleep(std::time::Duration::from_millis(20));
        }
        assert_eq!(studio.field_views.fields.as_ref().map(|f| f.step), Some(5), "the scenes have the run's saved fields to show");

        ok(&mut studio.session, "results.open", json!({}));
        studio.ribbon_tab = Some(Tab::Solve);
        window(&mut studio);
        let drawn = window(&mut studio);
        assert!(drawn.contains_key("Showing saved state: run 1, iteration 5"), "{:?}", drawn.keys());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Draw the whole window, without one, in every tab, on a small and on a wide screen.
    #[test]
    fn the_window_draws_every_tab_narrow_and_wide() {
        let ctx = egui::Context::default();
        let cc = eframe::CreationContext::_new_kittest(ctx.clone());
        let mut studio = Studio::new(&cc, None);
        let mut frame = eframe::Frame::_new_kittest();
        studio.start_page = false;
        for width in [900.0, 1400.0] {
            for tab in Tab::ALL {
                studio.ribbon_tab = Some(tab);
                studio.prefs.output_open = tab == Tab::View;
                let size = egui::vec2(width, 560.0);
                let raw = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)), ..Default::default() };
                ctx.run_ui(raw, |ui| eframe::App::ui(&mut studio, ui, &mut frame)).drop_without_applying_deltas();
            }
        }
    }

    #[test]
    fn the_set_up_buttons_find_their_nodes() {
        let case = fluidcraft::case::Case::default();
        for go in [Go::Geometry, Go::Material, Go::Boundaries, Go::Initial] {
            assert!(go_target(&case, true, go).is_some(), "{go:?}");
        }
    }

    #[test]
    fn a_run_greys_what_would_change_the_set_up() {
        use crate::palette::Act as Pal;
        let solution = crate::solution::State { running: true, live: false, outdated: None, step: 3, what: "step", blocker: None, step_size: 1, run: 1, kept: Default::default() };
        let now = Now { solution, restart: None, can_mesh: true, has_run: true, has_physics: true, refined: false };
        for a in [Act::Palette(Pal::ImportPart), Act::Palette(Pal::GenerateMesh), Act::Palette(Pal::Step), Act::Palette(Pal::ClearSolution), Act::CheckMesh, Act::Continue] {
            assert!(now.why(&a).is_some(), "{a:?}");
        }
        assert!(now.why(&Act::Palette(Pal::Report)).is_none());
    }
}
