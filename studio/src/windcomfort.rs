// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tools > Wind comfort…: how much of the time it blows too hard for people on foot round the case's buildings. The
//! wind of the place comes from a weather file, the flow is run for the wind from each direction, and a map shows the
//! classes of a standard. It drives the `wind_comfort.*` commands an agent uses.
//!
//! What it shows of the study is found on a thread of its own: the buildings of a whole quarter take a moment to make.
//! It changes nothing itself: it asks Studio to run the commands ([`Asked`]) and gets their answers.

use crate::preflight::{error_text, ok_text};
use eframe::egui::{self, Color32, Pos2, Stroke, TextureHandle, TextureOptions};
use fluidcraft::case::{Case, RunKind};
use fluidcraft::preflight::{level_of, Level};
use fluidcraft_api::changes::{self, Changed};
use fluidcraft_api::wind_comfort::{all, outlook, shares, time_left, without_gusts, Known, Outlook, Shares, StudySolver};
use fluidcraft_api::Session;
use fluidcraft_case::units::In;
use fluidcraft_case::wind::Land;
use fluidcraft_case::wind_comfort::{PointWind, WindComfort, WindStandard};
use fluidcraft_report::wind_comfort::{bearing, danger_limit, limit, small_share, CLASS_COLOURS, RISK_COLOUR};
use fluidcraft_report::Lang;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{channel, Receiver};

/// What is known of the study of a case.
struct Study {
    known: Known,
    /// What was changed in the case since its directions were run, which is why they are to be run again.
    changed: Vec<Changed>,
    outlook: Vec<Outlook>,
    /// What it is like on the ground, or what is missing to say it.
    ground: Result<Ground, String>,
}

/// The map: what it is like at each of its points, how it is divided over the classes, and the buildings.
struct Ground {
    settings: WindComfort,
    points: Vec<Option<PointWind>>,
    /// The bearing most of the hard wind comes from at each of them.
    from: Vec<Option<f64>>,
    shares: Shares,
    buildings: Vec<Vec<[f64; 2]>>,
    open_land: Option<PointWind>,
}

impl Study {
    fn of(known: Known, settings: WindComfort) -> Study {
        let ground = known.judged(&settings).and_then(|points| {
            let buildings = known.plan.buildings(known.plan.level(&settings)?);
            let found = known.winds(&settings)?;
            let winds = all(&found);
            let from = (0..points.len()).map(|i| known.plan.mostly_from(&settings, &winds, i)).collect();
            Ok(Ground { shares: shares(settings.standard, &points), open_land: known.plan.open_land(&settings), buildings, from, points, settings })
        });
        Study { outlook: outlook(&known), known, changed: vec![], ground }
    }
}

/// The study of `case`, which is saved in `file`, with the results in `out`.
fn study(case: &Case, out: &Path, file: Option<&Path>) -> Result<Study, String> {
    let known = Known::of(case, out)?;
    let changed = known.changed(case, file);
    Ok(Study { changed, ..Study::of(known, case.wind_comfort.clone().unwrap_or_default()) })
}

/// What the study was found for: the case, where its results are, and how many directions the study had run.
type For = (Case, PathBuf, usize);

/// How the tunnel is to be made ready, as picked in the window. What is not picked follows the case.
#[derive(Default)]
struct Tunnel {
    land: Option<Land>,
    level: Option<Level>,
    solver: StudySolver,
    /// What was done to the case the last time, in sentences.
    did: Vec<String>,
}

#[derive(Default)]
pub struct WindComfortWindow {
    pub open: bool,
    tunnel: Tunnel,
    /// The study as it was last found, and what for.
    found: Option<(For, Result<Study, String>)>,
    /// The study being found.
    finding: Option<(For, Receiver<Result<Study, String>>)>,
    /// The map's picture, for the light or the dark theme, of the study last found.
    picture: Option<(bool, TextureHandle)>,
}

/// What the window asks Studio to do.
#[derive(Debug, PartialEq)]
pub enum Asked {
    /// Run this command, and tell the window what came of it ([`WindComfortWindow::done`]).
    Run(&'static str, Value),
    /// Show the flow of one of the directions: its case, and where the wind is from.
    Wind(PathBuf, String),
}

/// The directions a study is usually run from.
const DIRECTIONS: [usize; 5] = [8, 12, 16, 24, 36];

fn solver_name(x: StudySolver) -> &'static str {
    match x {
        StudySolver::FiniteVolume => "Finite volume, steady",
        StudySolver::Lattice => "Lattice Boltzmann, with gusts",
    }
}

/// The button that opens the window, for a case that is made for it.
pub fn button(ui: &mut egui::Ui) -> bool {
    ui.button("Wind comfort…").on_hover_text("Run the wind from every direction, and see where it blows too hard for people on foot").clicked()
}

/// How many directions the session's study has run, and of how many: a new number is a reason to look again.
fn ran(s: &Session) -> usize {
    s.wind_comfort.as_ref().map_or(0, |h| h.progress(|p| p.ended.len() + 1000 * p.todo.len()))
}

impl WindComfortWindow {
    /// Look again when the case has changed or a direction has been run since the study was last found.
    fn refresh(&mut self, ctx: &egui::Context, s: &Session) {
        if let Some((what, answer)) = &self.finding {
            match answer.try_recv() {
                Ok(r) => {
                    self.found = Some((what.clone(), r));
                    (self.finding, self.picture) = (None, None);
                }
                Err(std::sync::mpsc::TryRecvError::Empty) => return,
                Err(_) => self.finding = None,
            }
        }
        let (ran, out) = (ran(s), s.output_dir());
        if s.case.wind_comfort.is_none() || self.found.as_ref().is_some_and(|((c, o, n), _)| *n == ran && *o == out && *c == s.case) {
            return;
        }
        let what: For = (s.case.clone(), out, ran);
        let (tx, rx) = channel();
        let (theirs, file, ctx) = (what.clone(), s.case_path.clone(), ctx.clone());
        std::thread::spawn(move || {
            let _ = tx.send(study(&theirs.0, &theirs.1, file.as_deref()));
            ctx.request_repaint();
        });
        self.finding = Some((what, rx));
    }

    /// Whether every direction has been run for the case as it stands, for the box above the tree: it is found with the
    /// window closed too, so a moment after a change the answer is no.
    pub fn all_run(&mut self, ctx: &egui::Context, s: &Session) -> bool {
        self.refresh(ctx, s);
        self.found.as_ref().is_some_and(|((c, ..), r)| *c == s.case && r.as_ref().is_ok_and(|k| k.known.missing().is_empty()))
    }

    /// A command the window asked for has been run.
    pub fn done(&mut self, id: &str, r: &Value) {
        match id {
            "wind_comfort.prepare" => {
                let did = r["did"].as_array().into_iter().flatten().filter_map(Value::as_str).map(str::to_string).collect();
                self.tunnel = Tunnel { solver: self.tunnel.solver, did, ..Default::default() };
            }
            // what the directions take is found anew: some of them run now
            "wind_comfort.start" => self.found = None,
            _ => {}
        }
    }

    /// Another case: nothing picked for the one before holds for it.
    pub fn another_case(&mut self) {
        *self = WindComfortWindow { open: self.open, ..Default::default() };
    }

    pub fn show(&mut self, ctx: &egui::Context, s: &Session) -> Vec<Asked> {
        let mut asked = vec![];
        if !self.open {
            return asked;
        }
        self.refresh(ctx, s);
        let mut open = self.open;
        // tall enough for a large map once there is one
        let judged = matches!(&self.found, Some((_, Ok(Study { ground: Ok(_), .. }))));
        let tall = if judged { 760f32 } else { 640.0 }.min(crate::modal::work_area(ctx).height() - 24.0).max(200.0);
        let least = if judged { tall } else { 0.0 };
        crate::modal::window(ctx, "Wind comfort").open(&mut open).default_size([760.0, tall]).min_height(least).show(ctx, |ui| self.ui(ui, s, &mut asked));
        self.open = open;
        asked
    }

    /// The wind tunnel round the buildings: where they come from, and the button that makes it ready for them.
    fn tunnel(&mut self, ui: &mut egui::Ui, s: &Session, asked: &mut Vec<Asked>) {
        let there = s.part.is_some();
        if !there {
            ui.horizontal_wrapped(|ui| {
                ui.label("The case has no buildings yet.");
                let tip = "OpenStreetMap data as the Overpass API gives it (with \"out geom\"), or GeoJSON: longitude and latitude, with the buildings' heights";
                if ui.button("Buildings from a map file…").on_hover_text(tip).clicked() {
                    if let Some(path) = rfd::FileDialog::new().add_filter("Map with buildings", &["json", "geojson"]).pick_file() {
                        asked.push(Asked::Run("geometry.import_buildings", json!({"path": path})));
                    }
                }
                ui.weak("A model of them (STL, 3MF or STEP) comes in under Geometry.");
            });
            ui.add_space(4.0);
        }
        let t = &mut self.tunnel;
        let rough = s.case.setup.regions.get(0).and_then(|r| r.main_inlet()).and_then(|b| b.wind).map(|w| w.roughness_length);
        let level = t.level.or(level_of(&s.case)).unwrap_or(Level::Draft);
        egui::Grid::new("wind_comfort_tunnel").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
            ui.label("Terrain").on_hover_text("What the wind blows over on its way to the buildings: the rougher, the less wind near the ground.");
            let shown = match (t.land, rough) {
                (Some(l), _) => l.label().to_string(),
                (None, Some(z)) if Land::nearest(z).roughness_length() != z => format!("Roughness length {z}", z = In(z, "m")),
                (None, z) => z.map_or(Land::default(), Land::nearest).label().to_string(),
            };
            egui::ComboBox::from_id_salt("wind_comfort_land").selected_text(shown).width(230.0).show_ui(ui, |ui| {
                for l in Land::ALL {
                    ui.selectable_value(&mut t.land, Some(l), l.label()).on_hover_text(format!("roughness length {}", In(l.roughness_length(), "m")));
                }
            });
            ui.end_row();

            ui.label("Fidelity").on_hover_text("How fine the cells are where people walk, and how long each direction runs.");
            egui::ComboBox::from_id_salt("wind_comfort_level").selected_text(level.label()).width(230.0).show_ui(ui, |ui| {
                for l in Level::ALL {
                    if ui.selectable_label(l == level, l.label()).on_hover_text(l.purpose()).clicked() {
                        t.level = Some(l);
                    }
                }
            });
            ui.end_row();

            ui.label("Solver").on_hover_text("Finite volume has the gusts of the wind in a turbulence model and finds the mean wind. The lattice follows the gusts in time, which takes a graphics card.");
            egui::ComboBox::from_id_salt("wind_comfort_solver").selected_text(solver_name(t.solver)).width(230.0).show_ui(ui, |ui| {
                for x in [StudySolver::FiniteVolume, StudySolver::Lattice] {
                    ui.selectable_value(&mut t.solver, x, solver_name(x));
                }
            });
            ui.end_row();
        });
        ui.add_space(4.0);
        ui.horizontal_wrapped(|ui| {
            let runs = s.running() || s.wind_comfort.as_ref().is_some_and(|h| h.running());
            let tip = "The ground at the foot of the buildings with the roughness of the land, the wind over it at the inlet, room round the buildings, and fine cells where people walk. One step in Undo.";
            let why = if runs { "Stop what runs first" } else { "Needs the buildings" };
            if ui.add_enabled(there && !runs, egui::Button::new("Make the tunnel ready")).on_hover_text(tip).on_disabled_hover_text(why).clicked() {
                let mut p = json!({"level": level, "solver": t.solver});
                if let Some(l) = t.land {
                    p["land"] = json!(l);
                }
                asked.push(Asked::Run("wind_comfort.prepare", p));
            }
            if there && s.case.wind_comfort.is_none() {
                let tip = "The case is a wind tunnel you have set up yourself: the buildings on its ground, a wind profile at its inlet, and the ground as a rough wall.";
                if ui.add_enabled(!runs, egui::Button::new("It is ready as it is")).on_hover_text(tip).clicked() {
                    asked.push(Asked::Run("wind_comfort.set", json!({})));
                }
            }
        });
        for line in &t.did {
            ui.label(line);
        }
    }

    /// What the runs take, their buttons and how far they have come stay in sight at the foot of the window. The rest
    /// scrolls over them.
    fn ui(&mut self, ui: &mut egui::Ui, s: &Session, asked: &mut Vec<Asked>) {
        if s.case.wind_comfort.is_some() {
            let foot = egui::Frame::NONE.inner_margin(egui::Margin { top: 6, ..Default::default() });
            egui::Panel::bottom("wind_comfort_runs").resizable(false).frame(foot).show(ui, |ui| self.runs(ui, s, asked));
        }
        egui::ScrollArea::vertical().auto_shrink([false, true]).show(ui, |ui| self.settings(ui, s, asked));
    }

    /// The wind tunnel, the standard and the wind of the place, and the map of what it is like there.
    fn settings(&mut self, ui: &mut egui::Ui, s: &Session, asked: &mut Vec<Asked>) {
        ui.label("How often it blows too hard for people walking, standing and sitting round the buildings. The wind is run from each direction on a copy of the case; the case itself is not changed.");
        ui.add_space(6.0);
        let Some(w) = s.case.wind_comfort.clone() else {
            ui.strong("The wind tunnel");
            self.tunnel(ui, s, asked);
            return;
        };
        let new = !self.tunnel.did.is_empty();
        egui::CollapsingHeader::new("The wind tunnel").id_salt("wind_comfort_tunnel_of").default_open(new).show(ui, |ui| self.tunnel(ui, s, asked));
        ui.add_space(4.0);
        let running = s.wind_comfort.as_ref().is_some_and(|h| h.running());
        let run = |asked: &mut Vec<Asked>, id: &'static str, p: Value| asked.push(Asked::Run(id, p));

        // the settings
        egui::Grid::new("wind_comfort_settings").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
            ui.label("Standard").on_hover_text("NEN 8100: how much of the time the wind passes 5 m/s. Lawson: the speed the wind passes 5 % of the time. Another standard needs no new runs.");
            let mut standard = w.standard;
            egui::ComboBox::from_id_salt("wind_comfort_standard").selected_text(standard.label()).width(220.0).show_ui(ui, |ui| {
                for x in WindStandard::ALL {
                    ui.selectable_value(&mut standard, x, x.label());
                }
            });
            if standard != w.standard {
                run(asked, "wind_comfort.set", json!({"standard": standard}));
            }
            ui.end_row();

            ui.label("Gusts").on_hover_text("Between buildings the wind can be gusty where its mean is low. With gusts, a place has the wind (mean + 3.5 standard deviations)/1.85 where that is more than the mean, as the City of London's guidelines ask for. NEN 8100 goes by the mean.");
            let mut gusts = w.counts_gusts();
            if ui.checkbox(&mut gusts, "count beside the mean wind").changed() {
                let own = (gusts != w.standard.counts_gusts()).then_some(gusts);
                run(asked, "wind_comfort.set", json!({"gusts": own}));
            }
            ui.end_row();

            ui.label("Wind of the place").on_hover_text("How often the wind comes from each direction and how strong it is then. Another station or other years need no new runs.");
            ui.horizontal_wrapped(|ui| {
                match &w.climate {
                    Some(c) => ui.label(format!("{}{:.1} in the mean, {} directions", if c.place.is_empty() { String::new() } else { format!("{}: ", c.place) }, In(c.mean(), "m/s"), c.sectors.len())),
                    None => ui.colored_label(crate::preflight::warning_text(ui), "none yet"),
                };
                let tip = "A CSV file with one row an hour: the wind speed and the direction it comes from, as seklima.met.no, KNMI and Open-Meteo give them";
                if ui.button("Read weather file…").on_hover_text(tip).clicked() {
                    if let Some(path) = rfd::FileDialog::new().add_filter("Hours of wind", &["csv", "CSV", "txt", "dat"]).pick_file() {
                        run(asked, "wind_comfort.climate", json!({"path": path}));
                    }
                }
            });
            ui.end_row();

            ui.label("Directions").on_hover_text("The wind is run once from each. 12 is usual, 36 gives finer maps.");
            ui.add_enabled_ui(!running, |ui| {
                let mut n = w.directions;
                egui::ComboBox::from_id_salt("wind_comfort_directions").selected_text(n.to_string()).width(70.0).show_ui(ui, |ui| {
                    for x in DIRECTIONS {
                        ui.selectable_value(&mut n, x, x.to_string());
                    }
                });
                if n != w.directions {
                    run(asked, "wind_comfort.set", json!({"directions": n}));
                }
            });
            ui.end_row();

            ui.label("Y axis points to").on_hover_text("Degrees clockwise from north, as the buildings stand in the case: 0 when +Y is north, 90 when it is east. Automatic reads it from the buildings: a drawing has north along +Y, a map knows its own, and what has been turned about Z since is counted in.");
            ui.add_enabled_ui(!running, |ui| {
                ui.horizontal(|ui| {
                    let now = w.y_axis.or(self.plan().map(|k| k.plan.y_axis)).unwrap_or(0.0);
                    let mut b = now;
                    let r = ui.add(egui::DragValue::new(&mut b).range(0.0..=360.0).speed(1.0).max_decimals(1).suffix("°"));
                    // (one change for each drag, not one for each step of it)
                    let id = r.id.with("bearing");
                    if r.changed() {
                        ui.data_mut(|d| d.insert_temp(id, b));
                    }
                    if r.drag_stopped() || r.lost_focus() {
                        if let Some(b) = ui.data_mut(|d| d.remove_temp::<f64>(id)).filter(|b| *b != now) {
                            run(asked, "wind_comfort.set", json!({"y_axis": b}));
                        }
                    }
                    if w.y_axis.is_some() {
                        if ui.small_button("Automatic").clicked() {
                            run(asked, "wind_comfort.set", json!({"y_axis": null}));
                        }
                    } else {
                        ui.weak("automatic");
                    }
                });
            });
            ui.end_row();
        });
        if let Some(h) = &s.wind_comfort {
            went_wrong(ui, h);
        }

        // what it is like there
        if let Some((_, Ok(k))) = &self.found {
            ui.separator();
            match &k.ground {
                Ok(g) => {
                    let dark = ui.visuals().dark_mode;
                    if self.picture.as_ref().is_none_or(|(d, _)| *d != dark) {
                        self.picture = Some((dark, ui.ctx().load_texture("wind comfort", picture(&k.known, g, dark), TextureOptions::NEAREST)));
                    }
                    // the height the rest leaves for the map before anything is scrolled
                    let left = ui.clip_rect().height() - (ui.cursor().top() - ui.min_rect().top()) - 8.0;
                    ui.horizontal_top(|ui| {
                        if let Some((_, t)) = &self.picture {
                            map(ui, &k.known, g, t, left);
                        }
                        ui.vertical(|ui| key(ui, g));
                    });
                }
                Err(_) if running => {}
                Err(e) => {
                    let left = !k.known.missing().is_empty();
                    let waits = match (left, w.climate.is_none()) {
                        (true, true) => Some("every direction has been run and the wind of the place has been read"),
                        (true, false) => Some("every direction has been run"),
                        (false, true) => Some("the wind of the place has been read"),
                        (false, false) => None,
                    };
                    ui.weak(waits.map_or(e.clone(), |w| format!("The map of the ground is drawn when {w}.")));
                }
            }
        }
    }

    /// What the directions take, the buttons that run and stop them, and how far they have come.
    fn runs(&mut self, ui: &mut egui::Ui, s: &Session, asked: &mut Vec<Asked>) {
        let running = s.wind_comfort.as_ref().is_some_and(|h| h.running());
        let run = |asked: &mut Vec<Asked>, id: &'static str, p: Value| asked.push(Asked::Run(id, p));
        let looking = self.finding.is_some();
        let (mut ready, mut left) = (false, 0);
        match self.found.as_ref().map(|(_, r)| r) {
            None => drop(ui.weak("Looking at the buildings…")),
            Some(Err(e)) => drop(ui.colored_label(error_text(ui), e)),
            Some(Ok(k)) => {
                left = k.known.missing().len();
                match k.outlook.iter().find_map(|d| d.errors.first()) {
                    Some(e) => drop(ui.colored_label(error_text(ui), e)),
                    None => ready = true,
                }
                if let Some(note) = without_gusts(&s.case) {
                    ui.colored_label(crate::preflight::warning_text(ui), note);
                }
                ui.horizontal_wrapped(|ui| {
                    ui.label(takes(&k.outlook));
                    if looking && !running {
                        ui.weak("looking again…");
                    }
                });
                if !running && !k.changed.is_empty() {
                    let told = ui.colored_label(crate::preflight::warning_text(ui), since(&k.changed));
                    if k.changed.len() > CHANGES {
                        told.on_hover_text(k.changed.iter().map(Changed::text).collect::<Vec<_>>().join("\n"));
                    }
                }
                if let Some(told) = k.known.other_versions(Lang::En) {
                    ui.horizontal_wrapped(|ui| {
                        ui.label(told);
                        if ui.add_enabled(ready && !running && !s.running(), egui::Button::new("Run them again")).clicked() {
                            let from: Vec<f64> = k.known.of_other_versions().map(|m| m.from).collect();
                            run(asked, "wind_comfort.start", json!({"from": from, "again": true}));
                        }
                    });
                }
            }
        }
        ui.horizontal_wrapped(|ui| {
            let why = if running {
                "The directions are being run"
            } else if s.running() {
                "Stop the running simulation first"
            } else if left == 0 {
                "Every direction has been run for the case as it stands"
            } else {
                "The case cannot run as it stands, for the reasons given"
            };
            let name = if left == 0 || self.plan().is_some_and(|k| k.missing().len() == k.measured.len()) { "Run the directions".to_string() } else { format!("Run the remaining {}", left) };
            if ui.add_enabled(ready && left > 0 && !running && !s.running(), egui::Button::new(name)).on_disabled_hover_text(why).clicked() {
                run(asked, "wind_comfort.start", json!({}));
            }
            if ui.add_enabled(running, egui::Button::new("Stop")).on_hover_text("The directions that are done are kept").clicked() {
                run(asked, "wind_comfort.stop", json!({}));
            }
            let judged = self.found.as_ref().is_some_and(|(_, r)| r.as_ref().is_ok_and(|k| k.ground.is_ok()));
            if ui.add_enabled(judged, egui::Button::new("Write report…")).on_disabled_hover_text("Needs every direction run and the wind of the place").clicked() {
                if let Some(path) = rfd::FileDialog::new().add_filter("HTML", &["html"]).set_file_name("wind comfort.html").save_file() {
                    run(asked, "wind_comfort.report", json!({"path": path}));
                }
            }
            if let Some(k) = self.plan().filter(|k| k.flows().next().is_some()) {
                egui::ComboBox::from_id_salt("wind_comfort_open").selected_text("Open the flow from…").width(160.0).show_ui(ui, |ui| {
                    for (from, case) in k.flows() {
                        let from = bearing(Lang::En, from);
                        if ui.selectable_label(false, &from).clicked() {
                            asked.push(Asked::Wind(case.to_path_buf(), from));
                        }
                    }
                });
            }
        });
        if let Some(h) = &s.wind_comfort {
            progress(ui, h, &s.case);
        }
    }

    /// What is known of the study last found.
    fn plan(&self) -> Option<&Known> {
        self.found.as_ref().and_then(|(_, r)| r.as_ref().ok()).map(|k| &k.known)
    }
}

/// How many changes the line about them has; all of them are in its hover text.
const CHANGES: usize = 4;

/// Why directions that have been run are to be run again, in a line.
fn since(changed: &[Changed]) -> String {
    format!("Changed since they were run: {}. What they found is kept, and counts again if you set that back.", changes::line(changed, CHANGES))
}

/// What the directions take, in a line.
fn takes(all: &[Outlook]) -> String {
    let left = all.iter().filter(|d| !d.done).count();
    let mut t = match left {
        0 => format!("All {} directions have been run", all.len()),
        n if n == all.len() => format!("{n} directions to run"),
        n => format!("{n} of {} directions left to run", all.len()),
    };
    if left > 0 {
        if let Some(n) = all.iter().filter_map(|d| d.cells).max() {
            let n = if n < 1_000_000 { format!("{} thousand", n.div_ceil(1000)) } else { format!("{:.2} M", n as f64 / 1e6) };
            t += &format!(", {n} cells and {:.1} GB each at most", all.iter().map(|d| d.memory).max().unwrap_or(0) as f64 / 1e9);
        }
        if let Some(s) = time_left(all).filter(|s| *s > 0.0) {
            t += &format!(", {} in all at most", fluidcraft::preflight::duration(s));
        }
    }
    t
}

/// Where the study is: a bar over the directions, the one that is running and how far that has come.
fn progress(ui: &mut egui::Ui, h: &fluidcraft_api::wind_comfort::StudyHandle, case: &Case) {
    h.progress(|p| {
        if p.state == "running" {
            let part = p.step.1.filter(|n| *n > 0).map_or(0.0, |n| (p.step.0 as f32 / n as f32).min(1.0));
            ui.horizontal_wrapped(|ui| {
                ui.add(egui::ProgressBar::new((p.ended.len() as f32 + part) / p.todo.len().max(1) as f32).desired_width(260.0).text(format!("{} / {}", p.ended.len(), p.todo.len())));
                if let Some(b) = p.current() {
                    let step = if case.solver.method.run_kind() == RunKind::Steady { "iteration" } else { "step" };
                    let there = match p.step {
                        (0, _) if case.solver.method.is_fv() => "its mesh is being made".to_string(),
                        (0, _) => "it starts".to_string(),
                        (n, None) => format!("{step} {n}"),
                        (n, Some(most)) => format!("{step} {n} of at most {most}"),
                    };
                    ui.label(format!("The wind from {}: {there}", bearing(Lang::En, b)));
                }
                if let Some(t) = p.seconds_left() {
                    ui.weak(format!("{} left", fluidcraft::preflight::duration(t)));
                }
            });
            ui.ctx().request_repaint_after(std::time::Duration::from_millis(500));
        }
    });
}

/// The directions that went wrong, and why.
fn went_wrong(ui: &mut egui::Ui, h: &fluidcraft_api::wind_comfort::StudyHandle) {
    h.progress(|p| {
        for (b, e) in p.todo.iter().zip(&p.ended).filter_map(|(b, e)| e.as_ref().map(|e| (b, e))) {
            ui.colored_label(error_text(ui), format!("The wind from {}: {e}", bearing(Lang::En, *b)));
        }
    });
}

fn colour(c: [u8; 3]) -> Color32 {
    Color32::from_rgb(c[0], c[1], c[2])
}

/// Whether the lines of a danger go through this dot of the map, which has `n` dots to a point. As on the report's
/// page each danger has lines of its own: the worse one's lie closer together, and slant the other way.
fn hatched(danger: usize, column: usize, row: usize, n: usize) -> bool {
    let (apart, slant) = if danger == 0 { (5 * n, 1) } else { (3 * n, 3 * n - 1) };
    (column + slant * row) % apart < n
}

/// Whether the lines of the buildings go round the place `[x, y]`.
fn in_a_building(lines: &[Vec<[f64; 2]>], [x, y]: [f64; 2]) -> bool {
    // how often they cross the line east of it, upwards less downwards
    let crosses = |(a, b): (&[f64; 2], &[f64; 2])| {
        let left = (b[0] - a[0]) * (y - a[1]) - (x - a[0]) * (b[1] - a[1]);
        i32::from(a[1] <= y && b[1] > y && left > 0.0) - i32::from(a[1] > y && b[1] <= y && left < 0.0)
    };
    lines.iter().flat_map(|l| l.iter().zip(l.iter().cycle().skip(1))).map(crosses).sum::<i32>() != 0
}

/// Dots of the picture of a map of so many points, along each side of one: enough for the walls to stand where they are.
fn dots([nx, ny]: [usize; 2]) -> usize {
    (720 / nx.max(ny).max(1)).clamp(1, 8)
}

/// The map's picture, [`dots`] along each side of its points, north or south up as the case has it: +Y up.
fn picture(k: &Known, g: &Ground, dark: bool) -> egui::ColorImage {
    let m = &k.plan.map;
    let ([nx, ny], n) = (m.count, dots(m.count));
    let classes = CLASS_COLOURS[usize::from(dark)].map(colour);
    let house = if dark { Color32::from_gray(70) } else { Color32::from_gray(222) };
    // the points round one, in the map
    let round = |i: usize| {
        let (x, y) = (i % nx, i / nx);
        [(x > 0).then(|| i - 1), (x + 1 < nx).then(|| i + 1), (y > 0).then(|| i - nx), (y + 1 < ny).then(|| i + nx)].into_iter().flatten()
    };
    let mut from_south = vec![house; nx * ny * n * n];
    for (i, p) in g.points.iter().enumerate() {
        // a point in a building is like the one beside it as far as the wall
        let Some(like) = p.as_ref().or_else(|| round(i).find_map(|j| g.points[j].as_ref())) else { continue };
        let walls = p.is_none() || round(i).any(|j| g.points[j].is_none());
        let [x, y] = m.point(i);
        for (a, b) in (0..n).flat_map(|b| (0..n).map(move |a| (a, b))) {
            let off = |c: usize| ((c as f64 + 0.5) / n as f64 - 0.5) * m.spacing;
            if walls && in_a_building(&g.buildings, [x + off(a), y + off(b)]) {
                continue;
            }
            let (column, row) = ((i % nx) * n + a, (i / nx) * n + b);
            let risk = like.danger.is_some_and(|d| hatched(d, column, row, n));
            from_south[row * nx * n + column] = if risk { colour(RISK_COLOUR) } else { classes[like.class.min(4)] };
        }
    }
    egui::ColorImage::new([nx * n, ny * n], from_south.chunks(nx * n).rev().flatten().copied().collect())
}

/// The map with the buildings and north, as large as the window has room for beside the key and in `high`, so that all
/// of it is in sight; pointing at a place says what it is like there.
fn map(ui: &mut egui::Ui, k: &Known, g: &Ground, picture: &TextureHandle, high: f32) {
    const LEAST: f32 = 220.0;
    let m = &k.plan.map;
    let [nx, ny] = m.count.map(|n| n as f32);
    // the key stands beside it
    let wide = (ui.available_width() - 280.0).max(LEAST);
    let cell = (wide / nx).min(high.max(LEAST) / ny);
    let (rect, r) = ui.allocate_exact_size(egui::vec2(nx * cell, ny * cell), egui::Sense::hover());
    let p = ui.painter_at(rect);
    p.image(picture.id(), rect, egui::Rect::from_min_max(Pos2::ZERO, Pos2::new(1.0, 1.0)), Color32::WHITE);
    let ink = ui.visuals().strong_text_color();
    let at = |[x, y]: [f64; 2]| {
        let [a, b] = [(x - m.first[0]) / m.spacing + 0.5, (y - m.first[1]) / m.spacing + 0.5];
        Pos2::new(rect.min.x + a as f32 * cell, rect.max.y - b as f32 * cell)
    };
    for line in &g.buildings {
        p.add(egui::Shape::closed_line(line.iter().map(|q| at(*q)).collect(), Stroke::new(1.0, ink)));
    }
    // north, in the corner
    let north = (-k.plan.y_axis).to_radians() as f32;
    let up = egui::vec2(north.sin(), -north.cos());
    let c = rect.right_top() + egui::vec2(-24.0, 24.0);
    p.circle(c, 18.0, ui.visuals().window_fill, Stroke::new(1.0, ink));
    p.arrow(c - up * 12.0, up * 20.0, Stroke::new(1.5, ink));
    p.text(c - up * 1.0 + up.rot90() * 7.0, egui::Align2::CENTER_CENTER, "N", egui::FontId::proportional(11.0), ink);
    let Some(q) = r.hover_pos() else { return };
    let place = [m.first[0] + (f64::from((q.x - rect.min.x) / cell) - 0.5) * m.spacing, m.first[1] + (f64::from((rect.max.y - q.y) / cell) - 0.5) * m.spacing];
    let Some(i) = m.nearest(place[0], place[1]) else { return };
    r.on_hover_ui_at_pointer(|ui| {
        let [x, y] = m.point(i);
        ui.weak(format!("x {x:.1}, y {y:.1}", x = In(x, "m"), y = In(y, "m")));
        match &g.points[i] {
            Some(p) => {
                say(ui, g.settings.standard, p);
                if let Some(b) = g.from[i] {
                    ui.label(format!("Hard wind mostly from {}", bearing(Lang::En, b)));
                }
            }
            None => drop(ui.label("In a building")),
        }
    });
}

/// What it is like at a point, in words.
fn say(ui: &mut egui::Ui, standard: WindStandard, p: &PointWind) {
    let c = &standard.classes()[p.class];
    ui.strong(format!("{}: {}", c.name, c.good_for));
    ui.label(format!("More than {} {} % of the time", In(standard.classes()[0].speed, "m/s"), small_share(p.percent)));
    ui.label(format!("Passes {:.1} 5 % of the time, {:.1} in the mean", In(p.strong, "m/s"), In(p.mean, "m/s")));
    if let Some(d) = p.danger {
        ui.colored_label(error_text(ui), standard.dangers()[d].what);
    }
}

/// A small square with the lines of a danger, for the key.
fn hatching(ui: &mut egui::Ui, danger: usize) {
    let (r, _) = ui.allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::hover());
    let risk = colour(RISK_COLOUR);
    // the dots of the map in one mesh: egui shows nothing of a rectangle as small as a dot
    let mut dots = egui::Mesh::default();
    for (column, row) in (0..14).flat_map(|row| (0..14).map(move |column| (column, row))) {
        if hatched(danger, column, row, 2) {
            let corner = r.left_bottom() + egui::vec2(column as f32, -1.0 - row as f32);
            dots.add_colored_rect(egui::Rect::from_min_size(corner, egui::Vec2::splat(1.0)), risk);
        }
    }
    ui.painter().add(dots);
    ui.painter().rect_stroke(r, 0.0, Stroke::new(1.0, risk), egui::StrokeKind::Inside);
}

/// The classes with their colours, how much of the ground is in each, and what the land would be like without the
/// buildings.
fn key(ui: &mut egui::Ui, g: &Ground) {
    let s = g.settings.standard;
    let colours = CLASS_COLOURS[usize::from(ui.visuals().dark_mode)].map(colour);
    ui.strong(format!("{}, {} above the ground", s.label(), In(g.settings.height(), "m")));
    ui.add_space(4.0);
    let swatch = |ui: &mut egui::Ui, c: Color32| {
        let (r, _) = ui.allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::hover());
        ui.painter().rect_filled(r, 3.0, c);
    };
    egui::Grid::new("wind_comfort_key").num_columns(4).spacing([8.0, 6.0]).show(ui, |ui| {
        for (i, c) in s.classes().iter().enumerate() {
            swatch(ui, colours[i]);
            ui.strong(c.name);
            ui.label(format!("{} %", small_share(100.0 * g.shares.classes[i])));
            ui.add(egui::Label::new(c.good_for).wrap()).on_hover_text(limit(Lang::En, s.classes(), i));
            ui.end_row();
        }
        for (i, (d, v)) in s.dangers().iter().zip(&g.shares.dangers).enumerate() {
            hatching(ui, i);
            ui.label("");
            ui.label(format!("{} %", small_share(100.0 * v)));
            ui.add(egui::Label::new(d.what).wrap()).on_hover_text(danger_limit(Lang::En, s.dangers(), i));
            ui.end_row();
        }
    });
    ui.add_space(6.0);
    if g.shares.dangers.iter().all(|v| *v == 0.0) {
        ui.colored_label(ok_text(ui), "The wind is no danger anywhere");
    }
    if let Some(p) = &g.open_land {
        ui.weak(format!("Without the buildings: class {}, {:.1} in the mean", s.classes()[p.class].name, In(p.mean, "m/s")));
    }
    ui.weak(if g.settings.counts_gusts() { "The mean wind of an hour, or its gusts divided by 1.85 where that is more" } else { "The mean wind of an hour: gusts are not in it" });
}

/// The window once every direction of the session's study has been run, for the tests: `wind(point)` is the mean wind at a
/// point of the map and how much it swings, as shares of the wind that comes in.
#[cfg(test)]
pub fn all_run(s: &Session, out: PathBuf, wind: impl Fn(usize) -> (f32, f32)) -> WindComfortWindow {
    use fluidcraft_api::wind_comfort::Measured;
    let mut known = study(&s.case, &out, None).unwrap().known;
    let plan = known.plan.clone();
    let over = |of: fn((f32, f32)) -> f32| -> Vec<Vec<Option<f32>>> {
        let level = |inside: &Vec<bool>| inside.iter().enumerate().map(|(i, house)| (!house).then(|| of(wind(i)))).collect();
        plan.inside.iter().map(level).collect()
    };
    let (share, swings) = (over(|w| w.0), over(|w| w.1));
    for (m, from) in known.measured.iter_mut().zip(&plan.bearings) {
        let (key, version, ended, basis) = Default::default();
        let (heights, share, swings) = (plan.heights.clone(), share.clone(), Some(swings.clone()));
        *m = Some(std::sync::Arc::new(Measured { from: *from, key, version, ended, drift: None, samples: 1, seconds: 60.0, heights, share, swings, basis }));
    }
    let found = Study::of(known, s.case.wind_comfort.clone().unwrap());
    WindComfortWindow { found: Some(((s.case.clone(), out, ran(s)), Ok(found))), ..Default::default() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::app::{past_the_window, texts_on};
    use fluidcraft_api::execute;

    fn run(s: &mut Session, id: &str, p: Value) -> Value {
        execute(s, id, p).unwrap_or_else(|e| panic!("{id}: {}", e.message)).json
    }

    fn house() -> Session {
        let mut s = Session::default();
        run(&mut s, "parts.add", json!({"name": "House", "source": {"type": "box", "size": [12.0, 8.0, 9.0]}, "placement": {"translate": [0.0, 0.0, 4.5]}}));
        s
    }

    /// What the window says at its own width, once nothing in it is cut off, there or in a narrower one.
    fn says(w: &mut WindComfortWindow, s: &Session) -> String {
        for wide in [600.0, 760.0] {
            let past = past_the_window(wide, |ui| w.ui(ui, s, &mut vec![]));
            assert!(past.is_empty(), "{wide} wide: {past:?}");
        }
        texts_on(760.0, |ui| w.ui(ui, s, &mut vec![])).into_iter().map(|t| t.0).collect::<Vec<_>>().join("\n")
    }

    /// What the window asks for when the button `on` is clicked.
    fn click(w: &mut WindComfortWindow, s: &Session, on: &str) -> Vec<Asked> {
        let texts = texts_on(760.0, |ui| w.ui(ui, s, &mut vec![]));
        let at = texts.iter().find(|t| t.0 == on).unwrap_or_else(|| panic!("no {on:?} in {texts:?}")).1 + egui::vec2(5.0, 5.0);
        let button = |pressed| egui::Event::PointerButton { pos: at, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        let (ctx, mut asked) = (egui::Context::default(), vec![]);
        // (the first frames lay out)
        for (i, events) in [vec![], vec![], vec![egui::Event::PointerMoved(at)], vec![button(true)], vec![button(false)]].into_iter().enumerate() {
            let screen_rect = Some(egui::Rect::from_min_size(Pos2::ZERO, egui::vec2(760.0, 4000.0)));
            let input = egui::RawInput { screen_rect, time: Some(0.05 * i as f64), events, ..Default::default() };
            ctx.run_ui(input, |ui| w.ui(ui, s, &mut asked)).drop_without_applying_deltas();
        }
        asked
    }

    #[test]
    fn the_tunnel_is_made_ready_with_a_button() {
        let (mut s, mut w) = (Session::default(), WindComfortWindow::default());
        let t = says(&mut w, &s);
        assert!(t.contains("no buildings yet") && t.contains("Buildings from a map file…") && !t.contains("ready as it is"), "{t}");
        assert_eq!(click(&mut w, &s, "Make the tunnel ready"), vec![], "there is nothing to make it ready for");

        s = house();
        let t = says(&mut w, &s);
        assert!(!t.contains("no buildings yet") && t.contains(Land::default().label()), "{t}");
        // a tunnel of one's own is taken as it is
        assert_eq!(click(&mut w, &s, "It is ready as it is"), vec![Asked::Run("wind_comfort.set", json!({}))]);
        w.tunnel.land = Some(Land::Farmland);
        w.tunnel.level = Some(Level::Draft);
        let p = json!({"land": "farmland", "level": "draft", "solver": "finite_volume"});
        assert_eq!(click(&mut w, &s, "Make the tunnel ready"), vec![Asked::Run("wind_comfort.prepare", p.clone())]);
        let r = run(&mut s, "wind_comfort.prepare", p);
        w.done("wind_comfort.prepare", &r);
        // it says what was done, and follows the case again
        let t = says(&mut w, &s);
        assert!(t.contains("roughness length of 0.1 m (farmland") && t.contains("Looking at the buildings…") && t.contains("Directions"), "{t}");
        assert!(w.tunnel.land.is_none() && t.contains("Farmland, scattered houses"), "{t}");
        w.another_case();
        assert!(!says(&mut w, &house()).contains("roughness length of"));
    }

    /// The button that runs the directions stays in sight in a window that is too low for the rest.
    #[test]
    fn the_runs_have_the_foot_of_the_window() {
        let (mut s, mut w) = (house(), WindComfortWindow::default());
        run(&mut s, "wind_comfort.prepare", json!({"level": "draft"}));
        let out = PathBuf::from("no such folder");
        w.found = Some(((s.case.clone(), out.clone(), 0), Ok(study(&s.case, &out, None).unwrap())));
        let (ctx, mut seen) = (egui::Context::default(), vec![]);
        // (the first frames lay out)
        for _ in 0..3 {
            let screen_rect = Some(egui::Rect::from_min_size(Pos2::ZERO, egui::vec2(760.0, 130.0)));
            let frame = ctx.run_ui(egui::RawInput { screen_rect, ..Default::default() }, |ui| w.ui(ui, &s, &mut vec![]));
            let text = |c: &egui::epaint::ClippedShape| match &c.shape {
                egui::Shape::Text(t) if c.clip_rect.contains_rect(t.visual_bounding_rect()) => Some(t.galley.text().to_string()),
                _ => None,
            };
            seen = frame.shapes.iter().filter_map(text).collect::<Vec<_>>();
            frame.drop_without_applying_deltas();
        }
        let all = texts_on(760.0, |ui| w.ui(ui, &s, &mut vec![]));
        assert!(seen.iter().any(|t| t == "Run the directions") && seen.len() + 5 < all.len(), "{seen:?} of {all:?}");
    }

    /// Give the case hours of wind to judge the ground by.
    fn read_weather(s: &mut Session, name: &str) {
        let file = std::env::temp_dir().join(format!("fluidcraft-studio-{name}-{}.csv", std::process::id()));
        let hours: String = (0..4000).map(|h| format!("2025-01-01T{h},{},{}\n", 1 + h * 7 % 13, h * 11 % 360)).collect();
        std::fs::write(&file, format!("time,wind_speed_10m (m/s),wind_direction_10m (°)\n{hours}")).unwrap();
        run(s, "wind_comfort.climate", json!({"path": file}));
        std::fs::remove_file(&file).unwrap();
    }

    /// All of the map is in sight without scrolling, also on a low screen, and it uses the room of a large one.
    #[test]
    fn the_map_is_as_large_as_the_window_has_room_for() {
        let mut s = house();
        run(&mut s, "wind_comfort.prepare", json!({"level": "draft"}));
        read_weather(&mut s, "map");
        let mut w = all_run(&s, s.output_dir(), |_| (0.8, 0.2));
        let mut side = |wide: f32, high: f32| {
            let (ctx, mut at) = (egui::Context::default(), None);
            // (the first frames lay out)
            for _ in 0..3 {
                let screen_rect = Some(egui::Rect::from_min_size(Pos2::ZERO, egui::vec2(wide, high)));
                w.picture = None;
                let frame = ctx.run_ui(egui::RawInput { screen_rect, ..Default::default() }, |ui| w.ui(ui, &s, &mut vec![]));
                let map = w.picture.as_ref().unwrap().1.id();
                at = frame.shapes.iter().find(|c| c.shape.texture_id() == map).map(|c| (c.shape.visual_bounding_rect(), c.clip_rect));
                frame.drop_without_applying_deltas();
            }
            let (map, seen) = at.unwrap();
            assert!(seen.expand(0.5).contains_rect(map), "{wide} x {high}: {map:?} in {seen:?}");
            map.height()
        };
        let [low, usual, large] = [side(740.0, 510.0), side(740.0, 720.0), side(1300.0, 1000.0)];
        assert!(low >= 220.0 && usual > low + 100.0 && large > usual + 150.0, "{low} {usual} {large}");
    }

    #[test]
    fn the_map_shows_the_classes_once_every_direction_is_run() {
        let (mut s, mut w) = (house(), WindComfortWindow::default());
        run(&mut s, "wind_comfort.prepare", json!({"level": "draft"}));
        let out = PathBuf::from("no such folder");
        let find = |s: &Session| study(&s.case, &out, None).unwrap();
        w.found = Some(((s.case.clone(), out.clone(), 0), Ok(find(&s))));
        let t = says(&mut w, &s);
        assert!(t.contains("12 directions to run, ") && t.contains(" thousand cells") && t.contains("none yet") && !t.contains("All 12"), "{t}");
        // what the map waits for, in words for people and not for agents
        assert!(t.contains("when every direction has been run and the wind of the place has been read") && !t.contains("wind_comfort."), "{t}");
        assert_eq!(click(&mut w, &s, "Run the directions"), vec![Asked::Run("wind_comfort.start", json!({}))]);
        assert!(!w.all_run(&egui::Context::default(), &s));
        // directions that were run before the case was changed are to be run again
        assert!(!t.contains("Changed since"), "{t}");
        let speed = Changed { what: "Speed".into(), from: Some("10".into()), to: Some("12 m/s".into()), ..Default::default() };
        w.found = Some(((s.case.clone(), out.clone(), 0), Ok(Study { changed: vec![speed], ..find(&s) })));
        let t = says(&mut w, &s);
        assert!(t.contains("Changed since they were run: Speed 10 → 12 m/s. What they found is kept, and counts again if you set that back."), "{t}");

        // the wind of the place, and each direction measured: calm to the west of the house, a gale to the east
        read_weather(&mut s, "wind");
        w.found = Some(((s.case.clone(), out.clone(), 0), Ok(find(&s))));
        let t = says(&mut w, &s);
        assert!(t.contains("is drawn when every direction has been run.") && !t.contains("wind_comfort."), "{t}");
        let plan = find(&s).known.plan;
        // calm but gusty to the west of the house, a gale to the east
        let wind = |i: usize| if plan.map.point(i)[0] < 0.0 { (0.1, 1.0) } else { (1.6, 0.1) };
        // the directions may be run before the wind of the place is read
        let climate = s.case.wind_comfort.as_mut().unwrap().climate.take();
        let t = says(&mut all_run(&s, out.clone(), wind), &s);
        assert!(t.contains("All 12 directions have been run") && t.contains("is drawn when the wind of the place has been read.") && !t.contains("wind_comfort."), "{t}");
        s.case.wind_comfort.as_mut().unwrap().climate = climate;
        w = all_run(&s, s.output_dir(), wind);
        let t = says(&mut w, &s);
        assert!(t.contains("All 12 directions have been run") && t.contains("Write report…") && t.contains("NEN 8100") && !t.contains("no danger anywhere"), "{t}");
        assert_eq!(click(&mut w, &s, "Run the directions"), vec![], "they have been run");
        // (which holds for the case as it was)
        assert!(w.all_run(&egui::Context::default(), &s));
        run(&mut s, "case.set", json!({"speed": 12.0}));
        assert!(!w.all_run(&egui::Context::default(), &s));

        // the picture has north up: the house in the middle, the best class to its left and danger to its right
        let Some((_, Ok(Study { known, ground: Ok(g), .. }))) = &w.found else { panic!("the ground is judged") };
        for dark in [false, true] {
            let p = picture(known, g, dark);
            let ([nx, ny], n, m) = (plan.map.count, dots(plan.map.count), &plan.map);
            assert_eq!(p.size, [nx * n, ny * n]);
            let near = |x: f64, y: f64| {
                let [a, b] = [(x - m.first[0]) / m.spacing + 0.5, (y - m.first[1]) / m.spacing + 0.5].map(|v| (v * n as f64) as usize);
                p.pixels[(ny * n - 1 - b) * nx * n + a]
            };
            let calm = colour(CLASS_COLOURS[usize::from(dark)][0]);
            assert_eq!(near(-10.0, 0.0), calm);
            // the class goes on as far as the wall, wherever that is between the points
            let west = g.buildings.iter().flatten().map(|p| p[0]).fold(f64::MAX, f64::min);
            let dot = m.spacing / n as f64;
            assert_eq!((near(west - 0.6 * dot, 0.0), near(west + 0.6 * dot, 0.0) == near(0.0, 0.0)), (calm, true));
            assert!(!CLASS_COLOURS[usize::from(dark)].map(colour).contains(&near(0.0, 0.0)), "a house has no class");
            assert!(p.pixels.contains(&colour(RISK_COLOUR)), "danger is hatched");
        }

        // the calm side has hard gusts, which count with the City of London's guidelines
        run(&mut s, "wind_comfort.set", json!({"standard": "lawson_lddc"}));
        let Some((_, Ok(Study { known, .. }))) = w.found.take() else { unreachable!() };
        let gusty = Study::of(known, s.case.wind_comfort.clone().unwrap());
        let there = gusty.ground.as_ref().unwrap().points[plan.map.nearest(-10.0, 0.0).unwrap()].unwrap();
        assert!(there.class == 4 && there.danger.is_some() && there.mean < 1.5, "{there:?}");
        w.found = Some(((s.case.clone(), s.output_dir(), ran(&s)), Ok(gusty)));
        assert_eq!(click(&mut w, &s, "count beside the mean wind"), vec![Asked::Run("wind_comfort.set", json!({"gusts": false}))]);
    }

    /// Limited risk and danger are told apart by their lines, not by the colour alone.
    #[test]
    fn each_danger_has_lines_of_its_own() {
        for n in [1, 2, 6] {
            let share = |danger| (0..900).filter(|i| hatched(danger, i % 30, i / 30, n)).count() as f64 / 900.0;
            assert!((share(0) - 0.2).abs() < 1e-9 && (share(1) - 1.0 / 3.0).abs() < 0.05, "{n}: {} {}", share(0), share(1));
            for (x, y) in (0..30).flat_map(|x| (1..30).map(move |y| (x, y))) {
                assert_eq!(hatched(0, x, y, n), hatched(0, x + 1, y - 1, n), "one falls");
                assert_eq!(hatched(1, x, y, n), hatched(1, x + 1, y + 1, n), "the other rises");
            }
        }
    }
}
