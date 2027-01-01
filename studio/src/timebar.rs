// SPDX-License-Identifier: AGPL-3.0-or-later
//! The time bar over the field scenes and Tools > Export animation: playback of the solution
//! history. The bar steps back and forward through the saved states of the run, plays and
//! pauses, loops and sets the speed; every open field scene follows, because the state shown is
//! the session's opened state (as after `results.open` and `scene.show_state`). The position is
//! view state, not case data. Export animation writes the states as PNG pictures and an MP4
//! when ffmpeg is found (`scene.animate`).

use crate::states::Asked;
use eframe::egui::{self, Color32, RichText};
use fluidcraft::case::{Case, SceneKind};
use fluidcraft_api::animation::{self, Request};
use fluidcraft_api::guard;
use fluidcraft_api::session::OpenedState;
use fluidcraft_api::states::{self, Listing, SavedState};
use fluidcraft_api::Session;
use fluidcraft_post::FieldSet;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{channel, Receiver};
use std::sync::Arc;
use std::time::{Duration, Instant};

/// A state being read on a thread of its own.
struct Loading {
    state: SavedState,
    folder: PathBuf,
    rx: Receiver<Result<FieldSet, String>>,
}

/// The saved states of a run as the bar plays them.
#[derive(Default)]
struct History {
    when: Option<Instant>,
    /// The session's run when the folder was read, whether it went, and the state that was open.
    of: Option<(u64, bool, Option<PathBuf>)>,
    folder: PathBuf,
    run: Option<u32>,
    states: Vec<SavedState>,
    running: bool,
}

pub struct TimeBar {
    history: History,
    playing: bool,
    looping: bool,
    /// States per second while playing.
    speed: f32,
    advanced: Option<Instant>,
    loading: Option<Loading>,
    /// Where the slider was dragged to while a state was being read.
    wanted: Option<usize>,
    /// A state to read as soon as the one being read is in.
    pending: Option<usize>,
}

impl Default for TimeBar {
    fn default() -> Self {
        TimeBar { history: History::default(), playing: false, looping: true, speed: 4.0, advanced: None, loading: None, wanted: None, pending: None }
    }
}

/// Leave only the states of the session's own run, whose folder is `run`, also while it has none.
/// The output folder can hold runs of another case: every new case starts out in the same one.
fn keep_own(states: &mut Vec<SavedState>, run: &Path) {
    states.retain(|x| x.file.starts_with(run));
}

/// Whether the run whose states are shown still goes: the session knows of its `own`, and the run
/// `run` of a folder says so itself.
fn goes(l: &Listing, own: Option<bool>, run: Option<u32>) -> bool {
    own.unwrap_or_else(|| l.runs.iter().any(|r| r.state == "running" && run.is_none_or(|n| n == r.run)))
}

impl TimeBar {
    fn refresh(&mut self, s: &Session) {
        // at once when the session's run starts or ends, or a state is opened or closed, too: the
        // window may not be drawn again after it
        let of = Some((s.run_id, s.running(), s.opened.as_ref().map(|o| o.state.file.clone())));
        if self.history.of == of && self.history.when.is_some_and(|t| t.elapsed() < Duration::from_secs(3)) {
            return;
        }
        (self.history.when, self.history.of) = (Some(Instant::now()), of);
        let own = s.run_dir.as_ref().filter(|_| s.opened.is_none());
        let (folder, listing) = match &s.opened {
            Some(o) => (o.folder.clone(), states::list(&o.folder)),
            None => (s.output_dir(), s.saved_states()),
        };
        self.history.states.clear();
        if let Ok(l) = listing {
            // the run of the state that is open; without one the session's own, or the one the case
            // shows when it is opened again, and no other's
            let run = match &s.opened {
                Some(o) => o.state.run,
                None => own.map(|_| s.run_number() as u32).or(match l.meant {
                    states::Meant::Run(n) => Some(n),
                    _ => None,
                }),
            };
            if run.is_some() || s.opened.is_some() {
                self.history.states = animation::history(&l, run);
            }
            if let Some(own) = own {
                keep_own(&mut self.history.states, own);
            }
            self.history.run = run.or_else(|| self.history.states.first().and_then(|x| x.run));
            self.history.running = goes(&l, own.map(|_| s.running()), self.history.run);
        }
        self.history.folder = folder;
    }

    /// Where the state shown now is in the history; None when the run's own fields are shown.
    fn here(&self, s: &Session) -> Option<usize> {
        let o = s.opened.as_ref()?;
        self.history.states.iter().position(|x| x.step == o.state.step && x.time == o.state.time)
    }

    /// Read the state at `index` of the history on a thread of its own. `case` is the open case,
    /// which gives the reference values a state's run did not keep (a fields file keeps its own,
    /// so the case is not copied for it).
    fn start_loading(&mut self, ctx: &egui::Context, index: usize, case: &Case) {
        let Some(state) = self.history.states.get(index).cloned() else { return };
        let case = (state.kind != states::StateKind::Fields).then(|| case.clone());
        let (tx, rx) = channel();
        let (st, repaint) = (state.clone(), ctx.clone());
        std::thread::Builder::new()
            .name("time bar".into())
            .spawn(move || {
                let _ = tx.send(guard::attempt(|| states::load(&st, case.as_ref(), &|_| {})));
                repaint.request_repaint();
            })
            .expect("time bar thread");
        self.advanced = Some(Instant::now());
        self.loading = Some(Loading { state, folder: self.history.folder.clone(), rx });
    }

    /// Take the state being read when it is ready.
    fn poll(&mut self, s: &mut Session, out: &mut Asked) {
        let Some(l) = &self.loading else { return };
        let done = match l.rx.try_recv() {
            Ok(Ok(set)) => {
                let set = Arc::new(set);
                s.opened = Some(OpenedState { state: l.state.clone(), folder: l.folder.clone(), fields: set.clone() });
                out.opened = Some(set);
                true
            }
            Ok(Err(e)) => {
                out.log.push((true, format!("cannot show {}: {e}", l.state.describe())));
                self.playing = false;
                true
            }
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                self.playing = false;
                true
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => false,
        };
        if done {
            self.loading = None;
            if let Some(i) = self.wanted.take() {
                self.pending = Some(i);
            }
        }
    }

    /// The bar. Nothing is drawn until the run has saved a state, nor for the only one of a run that
    /// has ended: the scenes show that already.
    pub fn ui(&mut self, ui: &mut egui::Ui, s: &mut Session) -> Asked {
        let mut out = Asked::default();
        self.pending = None;
        self.poll(s, &mut out);
        self.refresh(s);
        let n = self.history.states.len();
        if n == 0 {
            self.playing = false;
            return out;
        }
        let here = self.here(s);
        let busy = self.loading.is_some();
        let one = n == 1 && !self.history.running;
        if one && s.opened.is_none() && !busy {
            self.playing = false;
            return out;
        }
        let mut go: Option<usize> = self.pending.take();
        let mut live = false;
        // the position to step from: the state shown, else the latest
        let at = here.unwrap_or(n - 1);
        if self.playing && !busy && go.is_none() {
            let due = self.advanced.is_none_or(|t| t.elapsed().as_secs_f32() >= 1.0 / self.speed.max(0.1));
            if due {
                if at + 1 < n {
                    go = Some(at + 1);
                } else if self.looping {
                    go = Some(0);
                } else {
                    self.playing = false;
                }
            }
        }
        // wraps: a row wider than its pane would widen the view under it
        ui.horizontal_wrapped(|ui| {
            let tip = |t: &str| t.to_string();
            let mut k = at + 1;
            if n > 1 {
                if ui.add_enabled(at > 0, egui::Button::new("|<").small()).on_hover_text(tip("First saved state")).clicked() {
                    go = Some(0);
                    self.playing = false;
                }
                if ui.add_enabled(at > 0, egui::Button::new("<").small()).on_hover_text(tip("Step back one saved state")).clicked() {
                    go = Some(at - 1);
                    self.playing = false;
                }
                let label = if self.playing { "Pause" } else { "Play" };
                if ui.add(egui::Button::new(label).small()).on_hover_text("Play the saved states one after the other: every field scene follows").clicked() {
                    self.playing = !self.playing;
                    if self.playing && at + 1 >= n && !self.looping {
                        go = Some(0);
                    }
                }
                if ui.add_enabled(at + 1 < n, egui::Button::new(">").small()).on_hover_text(tip("Step forward one saved state")).clicked() {
                    go = Some(at + 1);
                    self.playing = false;
                }
                if ui.add_enabled(at + 1 < n, egui::Button::new(">|").small()).on_hover_text(tip("Last saved state")).clicked() {
                    go = Some(n - 1);
                    self.playing = false;
                }
                ui.spacing_mut().slider_width = (ui.available_width() - 330.0).clamp(80.0, 600.0);
                let r = ui.add(egui::Slider::new(&mut k, 1..=n).show_value(false)).on_hover_text("Drag over the saved states of the run");
                if r.changed() {
                    go = Some(k - 1);
                    self.playing = false;
                }
            }
            if n > 1 {
                ui.label(format!("State {} of {}", k, n));
            }
            // (one opened from another folder is not among them)
            let other = s.opened.as_ref().filter(|_| here.is_none() && !busy);
            ui.label(other.map_or(&self.history.states[k - 1], |o| &o.state).of_run());
            if n > 1 {
                ui.checkbox(&mut self.looping, "Loop").on_hover_text("Start again from the first state after the last");
                ui.add(egui::DragValue::new(&mut self.speed).range(0.2..=60.0).speed(0.1).suffix(" states/s")).on_hover_text("How fast Play goes");
            }
            if s.opened.is_some() {
                live = back(ui, s);
            } else {
                ui.label(RichText::new("showing the run's own fields").weak());
            }
            if self.history.running {
                ui.label(RichText::new("run going: new states appear as it saves them").color(Color32::from_gray(140)));
            }
            if busy {
                ui.spinner();
            }
        });
        if live {
            s.opened = None;
            out.closed = true;
            self.playing = false;
            self.wanted = None;
        }
        if let Some(i) = go {
            if busy {
                self.wanted = Some(i);
            } else {
                self.start_loading(ui.ctx(), i, &s.case);
            }
        }
        if self.playing {
            ui.ctx().request_repaint_after(Duration::from_millis(50));
        }
        out
    }
}

// --------------------------------------------------------------- the track under the window

impl TimeBar {
    /// The run `run` as a track: filled as far as step `step` of `total`, with a mark for each
    /// saved state. A click on a mark shows that state.
    pub fn track(&mut self, ui: &mut egui::Ui, s: &mut Session, run: u64, step: usize, total: Option<usize>) -> Asked {
        let mut out = Asked::default();
        self.poll(s, &mut out);
        if let Some(i) = self.pending.take() {
            self.start_loading(ui.ctx(), i, &s.case);
        }
        self.refresh(s);
        // only this run's states: the history can be of an earlier run, one opened or one of the
        // case before
        let dir = s.run_dir.clone();
        let own = |x: &SavedState| dir.as_ref().is_some_and(|d| x.file.starts_with(d));
        let end = track_end(step, total, self.history.states.iter().filter(|x| own(x)).filter_map(|x| x.step));
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("Run {run}")).strong());
            if s.opened.is_some() && back(ui, s) {
                s.opened = None;
                out.closed = true;
                self.playing = false;
                self.wanted = None;
            }
            let (rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 14.0), egui::Sense::hover());
            let line = rect.shrink2(egui::vec2(6.0, 5.0));
            let x = |n: u64| line.left() + line.width() * (n as f32 / end as f32).min(1.0);
            let v = ui.visuals();
            let (rail, done, mark, shown) = (v.widgets.inactive.bg_fill, v.selection.bg_fill, v.text_color(), crate::preflight::WARN);
            let painter = ui.painter();
            painter.rect_filled(line, 2.0, rail);
            painter.rect_filled(egui::Rect::from_min_max(line.min, egui::pos2(x(step as u64), line.bottom())), 2.0, done);
            let here = self.here(s);
            let n = self.history.states.len();
            let mut go = None;
            for (i, state) in self.history.states.iter().enumerate().filter(|(_, x)| own(x)) {
                // a state that keeps no step (a fields file) stands in its turn
                let at = state.step.map_or(line.left() + line.width() * (i + 1) as f32 / n as f32, |k| x(k));
                let c = egui::pos2(at, rect.center().y);
                let r = ui.interact(egui::Rect::from_center_size(c, egui::vec2(10.0, 14.0)), ui.scope_id().with(("saved state", i)), egui::Sense::click());
                let size = if r.hovered() || here == Some(i) { 6.0 } else { 4.5 };
                let diamond = vec![c - egui::vec2(0.0, size), c + egui::vec2(size, 0.0), c + egui::vec2(0.0, size), c - egui::vec2(size, 0.0)];
                ui.painter().add(egui::Shape::convex_polygon(diamond, if here == Some(i) { shown } else { mark }, egui::Stroke::NONE));
                if r.on_hover_text(format!("Saved state: {}. Click to show it.", state.moment())).clicked() {
                    go = Some(i);
                }
            }
            if let Some(i) = go {
                self.playing = false;
                if self.loading.is_some() {
                    self.wanted = Some(i);
                } else {
                    self.start_loading(ui.ctx(), i, &s.case);
                }
            }
        });
        out
    }
}

/// The button that closes the saved state that is open. "Live" while the session's run goes.
fn back(ui: &mut egui::Ui, s: &Session) -> bool {
    let (word, tip) = if s.running() {
        ("Live", "Close the state shown and show the run's own fields again")
    } else {
        ("Close", "Close the state shown and show what the case itself ended with again")
    };
    ui.small_button(word).on_hover_text(tip).clicked()
}

/// The step at the right end of the track: the run's last, else the furthest seen.
fn track_end(step: usize, total: Option<usize>, saved: impl Iterator<Item = u64>) -> u64 {
    total.filter(|t| *t > 0).map_or_else(|| saved.chain([step as u64]).max().unwrap_or(0), |t| t as u64).max(1)
}

#[cfg(test)]
mod track_tests {
    use super::*;

    #[test]
    fn the_track_ends_at_the_runs_last_step_or_the_furthest_seen() {
        assert_eq!(track_end(40, Some(100), [20].into_iter()), 100);
        assert_eq!(track_end(40, None, [20, 60].into_iter()), 60);
        assert_eq!(track_end(0, None, [].into_iter()), 1);
    }
}

// --------------------------------------------------------------- Tools > Export animation

enum Msg {
    Progress(usize, usize),
    Done(Result<animation::Written, String>),
}

struct Job {
    rx: Receiver<Msg>,
    cancel: Arc<AtomicBool>,
    done: Arc<AtomicUsize>,
    total: usize,
    started: Instant,
}

const SIZES: [(u32, u32, &str); 4] = [(1280, 720, "1280 x 720 (HD)"), (1920, 1080, "1920 x 1080 (Full HD)"), (640, 360, "640 x 360 (small)"), (3840, 2160, "3840 x 2160 (4K)")];

/// Tools > Export animation: the saved states of a run drawn as numbered PNG pictures and an MP4.
pub struct ExportWindow {
    pub open: bool,
    scene: String,
    from: Option<u64>,
    to: Option<u64>,
    every: usize,
    fps: u32,
    size: usize,
    mp4: bool,
    dir: String,
    ffmpeg: Option<Option<PathBuf>>,
    job: Option<Job>,
    last: Option<Result<animation::Written, String>>,
}

impl Default for ExportWindow {
    fn default() -> Self {
        ExportWindow { open: false, scene: String::new(), from: None, to: None, every: 1, fps: 10, size: 0, mp4: true, dir: String::new(), ffmpeg: None, job: None, last: None }
    }
}

/// Scenes that have a solution to draw: field scenes and velocity planes.
fn scenes(case: &Case) -> Vec<String> {
    case.scenes.iter().filter(|s| matches!(s.kind, SceneKind::Field(_) | SceneKind::VelocityHorizontal | SceneKind::VelocityVertical)).map(|s| s.name.clone()).collect()
}

impl ExportWindow {
    /// Open the window on scene `name` (when it is one that can be drawn).
    pub fn open_for(&mut self, name: Option<&str>) {
        if let Some(n) = name {
            self.scene = n.to_string();
        }
        self.open = true;
    }

    /// The window. `saved` gives the case's saved states ([`Session::saved_states`]), of which it
    /// draws the run that is meant.
    pub fn show(&mut self, ctx: &egui::Context, case: &Case, output: &Path, saved: &dyn Fn() -> Result<Listing, String>) -> Vec<(bool, String)> {
        let mut log = vec![];
        self.poll(&mut log);
        if !self.open {
            return log;
        }
        let names = scenes(case);
        if !names.contains(&self.scene) {
            self.scene = names.first().cloned().unwrap_or_default();
        }
        if self.dir.is_empty() {
            self.dir = output.join("animation").display().to_string();
        }
        let ffmpeg = self.ffmpeg.get_or_insert_with(animation::find_ffmpeg).clone();
        let listing = saved().ok();
        let history = listing.as_ref().map(|l| animation::history(l, None)).unwrap_or_default();
        let first = history.first().and_then(|s| s.step);
        let last = history.last().and_then(|s| s.step);
        let count = animation::select(&history, self.from, self.to, self.every).len();
        let mut open = self.open;
        crate::modal::window(ctx, "Export animation").open(&mut open).default_width(520.0).show(ctx, |ui| {
            ui.label("Draw a scene at the states a run saved, one picture each, and make a video of them. The pictures are numbered PNG files; the MP4 is made when ffmpeg is installed. (STAR-CCM+: Export Animation; Fluent: Solution Animation video)");
            ui.add_space(6.0);
            let busy = self.job.is_some();
            ui.add_enabled_ui(!busy, |ui| {
                egui::Grid::new("animation_settings").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
                    ui.label("Scene");
                    egui::ComboBox::from_id_salt("animation_scene").selected_text(if self.scene.is_empty() { "(no field scene)" } else { &self.scene }).width(260.0).show_ui(ui, |ui| {
                        for n in &names {
                            ui.selectable_value(&mut self.scene, n.clone(), n);
                        }
                    });
                    ui.end_row();
                    ui.label("Time steps");
                    ui.horizontal(|ui| {
                        let mut a = self.from.or(first).unwrap_or(0);
                        let mut b = self.to.or(last).unwrap_or(0);
                        if ui.add(egui::DragValue::new(&mut a).prefix("from ")).changed() {
                            self.from = Some(a);
                        }
                        if ui.add(egui::DragValue::new(&mut b).prefix("to ")).changed() {
                            self.to = Some(b);
                        }
                        if ui.small_button("All").clicked() {
                            (self.from, self.to) = (None, None);
                        }
                    });
                    ui.end_row();
                    ui.label("Every");
                    ui.horizontal(|ui| {
                        ui.add(egui::DragValue::new(&mut self.every).range(1..=1000));
                        ui.weak("saved state");
                        ui.add_space(12.0);
                        ui.add(egui::DragValue::new(&mut self.fps).range(1..=120));
                        ui.weak("frames per second");
                    });
                    ui.end_row();
                    ui.label("Size");
                    egui::ComboBox::from_id_salt("animation_size").selected_text(SIZES[self.size].2).width(260.0).show_ui(ui, |ui| {
                        for (i, s) in SIZES.iter().enumerate() {
                            ui.selectable_value(&mut self.size, i, s.2);
                        }
                    });
                    ui.end_row();
                    ui.label("Folder");
                    ui.horizontal(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut self.dir).desired_width(300.0));
                        if ui.small_button("Pick…").clicked() {
                            if let Some(p) = rfd::FileDialog::new().pick_folder() {
                                self.dir = p.display().to_string();
                            }
                        }
                    });
                    ui.end_row();
                    ui.label("Video");
                    ui.horizontal(|ui| {
                        ui.add_enabled(ffmpeg.is_some(), egui::Checkbox::new(&mut self.mp4, "Make an MP4"))
                            .on_disabled_hover_text("ffmpeg was not found on the PATH: install it (or set FLUIDCRAFT_FFMPEG) to get a video; the pictures are written anyway");
                        match &ffmpeg {
                            Some(p) => ui.weak(p.display().to_string()),
                            None => ui.label(RichText::new("ffmpeg not found: only the pictures are written").color(Color32::from_rgb(190, 110, 20))),
                        };
                    });
                    ui.end_row();
                });
            });
            ui.add_space(6.0);
            if history.is_empty() {
                ui.weak("The run has no saved states yet: runs save them as Solver > Save fields says and when they end.");
            } else {
                ui.weak(format!("{count} of {} saved states: {count} pictures", history.len()));
            }
            ui.add_space(4.0);
            match &self.job {
                Some(j) => {
                    let f = j.done.load(Ordering::Relaxed) as f32 / j.total.max(1) as f32;
                    ui.add(egui::ProgressBar::new(f).show_percentage().text(format!("picture {} of {}   {:.0} s", j.done.load(Ordering::Relaxed), j.total, j.started.elapsed().as_secs_f64())));
                    if ui.button("Stop").clicked() {
                        j.cancel.store(true, Ordering::Relaxed);
                    }
                    ctx.request_repaint_after(Duration::from_millis(300));
                }
                None => {
                    let can = !self.scene.is_empty() && count > 0;
                    let export = ui.add_enabled(can, egui::Button::new(RichText::new("Export").strong())).on_hover_text("Draw the pictures and make the video").clicked();
                    if let Some(l) = listing.clone().filter(|_| export) {
                        self.start(ctx, case, l, count, ffmpeg.is_some());
                    }
                }
            }
            match &self.last {
                Some(Ok(w)) => {
                    ui.separator();
                    ui.label(format!("Wrote {} pictures to {}{}", w.frames.len(), w.dir.display(), if w.cancelled { " (stopped before the last)" } else { "" }));
                    if let Some(m) = &w.mp4 {
                        ui.horizontal(|ui| {
                            ui.label(format!("Video: {}", m.display()));
                            if ui.small_button("Play").clicked() {
                                crate::app::open_in_browser(m);
                            }
                        });
                    }
                    for n in &w.notes {
                        ui.label(RichText::new(n).color(Color32::from_rgb(190, 110, 20)));
                    }
                    if ui.button("Show folder").clicked() {
                        crate::app::open_in_browser(&w.dir);
                    }
                }
                Some(Err(e)) => {
                    ui.separator();
                    ui.label(RichText::new(e).color(Color32::from_rgb(200, 60, 40)));
                }
                None => {}
            }
        });
        self.open = open;
        log
    }

    fn start(&mut self, ctx: &egui::Context, case: &Case, l: Listing, total: usize, ffmpeg: bool) {
        let (w, h, _) = SIZES[self.size];
        let mut req = Request::new(&self.scene, PathBuf::from(self.dir.trim()));
        (req.from, req.to, req.every, req.fps, req.width, req.height, req.mp4) = (self.from, self.to, self.every.max(1), self.fps.max(1), w, h, self.mp4 && ffmpeg);
        let (tx, rx) = channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let done = Arc::new(AtomicUsize::new(0));
        let (stop, count, repaint) = (cancel.clone(), done.clone(), ctx.clone());
        let case = case.clone();
        std::thread::Builder::new()
            .name("export animation".into())
            .spawn(move || {
                let r = guard::attempt(|| {
                    animation::export(&case, &l, &req, &mut |a, b| {
                        count.store(a, Ordering::Relaxed);
                        let _ = tx.send(Msg::Progress(a, b));
                        repaint.request_repaint();
                    }, &stop)
                });
                let _ = tx.send(Msg::Done(r));
                repaint.request_repaint();
            })
            .expect("animation thread");
        self.last = None;
        self.job = Some(Job { rx, cancel, done, total, started: Instant::now() });
    }

    fn poll(&mut self, log: &mut Vec<(bool, String)>) {
        let Some(j) = &mut self.job else { return };
        while let Ok(m) = j.rx.try_recv() {
            match m {
                Msg::Progress(a, b) => j.total = b.max(a),
                Msg::Done(r) => {
                    match &r {
                        Ok(w) => log.push((false, format!("animation: wrote {} pictures to {}{}", w.frames.len(), w.dir.display(), w.mp4.as_ref().map(|m| format!(" and {}", m.display())).unwrap_or_default()))),
                        Err(e) => log.push((true, format!("Export animation: {e}"))),
                    }
                    self.last = Some(r);
                    self.job = None;
                    return;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn state(step: Option<u64>) -> SavedState {
        SavedState { run: Some(1), step, time: 1.25, steady: false, kind: states::StateKind::Fields, file: PathBuf::from("a"), bytes: 1, saved_ms: 0 }
    }

    #[test]
    fn a_run_of_this_session_shows_its_own_states_only() {
        let saved = |file: &str| SavedState { file: PathBuf::from(file), ..state(Some(51)) };
        let mut states = vec![saved("/results/001/fields/51.fc")];
        // the run that is going makes its mesh: the state of the case before it is not one of its own
        keep_own(&mut states, Path::new("/results/002"));
        assert!(states.is_empty());
        let mut states = vec![saved("/results/002/fields/50.fc"), saved("/results/002/fields/100.fc")];
        keep_own(&mut states, Path::new("/results/002"));
        assert_eq!(states.len(), 2);
    }

    #[test]
    fn whether_a_run_goes_is_told_of_the_one_whose_states_are_shown() {
        let entry = |run: u32, state: &str| states::RunEntry { run, folder: PathBuf::from("a"), state: state.into(), solver: "fv".into(), time: 1.0, steps: 10 };
        let l = Listing {
            folder: PathBuf::from("a"),
            kind: states::FolderKind::Output,
            runs: vec![entry(1, "finished"), entry(2, "running")],
            states: vec![],
            mesh: None,
            meant: Default::default(),
        };
        // run 1 was opened while run 2 goes
        assert!(!goes(&l, None, Some(1)) && goes(&l, None, Some(2)) && goes(&l, None, None));
        // the session's own run has ended whatever a folder read before that says
        assert!(!goes(&l, Some(false), Some(2)) && goes(&l, Some(true), Some(1)));
    }

    #[test]
    fn the_export_window_offers_field_scenes_and_planes_only() {
        let case = Case::default();
        let names = scenes(&case);
        assert!(names.iter().all(|n| case.scenes.by_name(n).is_some_and(|s| !matches!(s.kind, SceneKind::Geometry | SceneKind::Mesh { .. }))), "{names:?}");
    }
}
