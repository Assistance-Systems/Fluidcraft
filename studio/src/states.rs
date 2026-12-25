// SPDX-License-Identifier: AGPL-3.0-or-later
//! File > Saved states…: every moment a run saved (its fields every so often, its restart
//! files), of the case's own runs or of any folder (another case, or a program such as the KCS
//! example that writes `restart/` and `mesh.vtu`). Any of them opens in the field scenes,
//! read-only, also while the run that writes them is still going; a restart file of the case's
//! own runs can be continued from. The list is what `results.states` gives an agent, and an
//! opened state is the session's, as after `results.open`.

use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft_api::guard;
use fluidcraft_api::states::{self, Listing, SavedState, StateKind};
use fluidcraft_api::Session;
use fluidcraft_post::FieldSet;
use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver};
use std::sync::{Arc, Mutex};

/// What the window asks Studio to do.
#[derive(Default)]
pub struct Asked {
    pub log: Vec<(bool, String)>,
    /// A state was read: show it in the field scenes.
    pub opened: Option<Arc<FieldSet>>,
    /// The opened state was closed: show the run's own fields again.
    pub closed: bool,
    /// Continue from this restart file (run.resume with file).
    pub resume: Option<PathBuf>,
    /// Export this state for ParaView: the state, its folder, and whether that is the case's own
    /// output folder.
    pub export: Option<(SavedState, PathBuf, bool)>,
}

/// A state being read on a thread of its own (a large mesh takes a while).
struct Loading {
    state: SavedState,
    folder: PathBuf,
    /// The fields, and what to tell about their reference values when they are not the run's own.
    rx: Receiver<Result<(FieldSet, Option<String>), String>>,
    note: Arc<Mutex<String>>,
    since: std::time::Instant,
}

#[derive(Default)]
pub struct StatesWindow {
    pub open: bool,
    /// The folder listed; None: the case's output folder.
    folder: Option<PathBuf>,
    listing: Option<Result<Listing, String>>,
    listed: Option<std::time::Instant>,
    loading: Option<Loading>,
}

fn size(bytes: u64) -> String {
    match bytes {
        0..=999_999 => format!("{:.0} kB", bytes as f64 / 1e3),
        1_000_000..=999_999_999 => format!("{:.0} MB", bytes as f64 / 1e6),
        _ => format!("{:.1} GB", bytes as f64 / 1e9),
    }
}

/// A moment that a run saved, with what it has of it.
struct Moment<'a> {
    /// What opens it: the file of its fields, or where there is none, which is slower, its restart file.
    open: &'a SavedState,
    /// What a run goes on from.
    restart: Option<&'a SavedState>,
    /// The size of its files together.
    bytes: u64,
}

impl Moment<'_> {
    /// Its files and what each of them is.
    fn files(&self) -> String {
        let of = |st: &SavedState| {
            let what = match st.kind {
                StateKind::Fields => "Every zone and field, which opens fast",
                StateKind::Restart => "The whole state of the solver, to go on from",
                StateKind::Vtu => "The fields of the cells as ParaView reads them",
            };
            format!("{what}: {}", st.file.display())
        };
        let other = self.restart.filter(|r| r.file != self.open.file);
        std::iter::once(self.open).chain(other).map(of).collect::<Vec<_>>().join("\n")
    }
}

/// The moments of `states`, each once, in the order of the first of its files.
fn moments(states: &[SavedState]) -> Vec<Moment<'_>> {
    let mut all: Vec<Moment> = vec![];
    for st in states {
        let restart = Some(st).filter(|st| st.can_continue());
        // the fields and the restart file of one step of a run
        let other = |m: &&mut Moment| {
            let kinds = [m.open.kind, st.kind];
            st.step.is_some() && (m.open.run, m.open.step) == (st.run, st.step) && kinds.contains(&StateKind::Fields) && kinds.contains(&StateKind::Restart)
        };
        match all.iter_mut().rev().find(other) {
            Some(m) => {
                m.bytes += st.bytes;
                m.restart = m.restart.or(restart);
                if st.kind == StateKind::Fields {
                    m.open = st;
                }
            }
            None => all.push(Moment { open: st, restart, bytes: st.bytes }),
        }
    }
    all
}

fn ago(ms: u64) -> String {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_millis() as u64)
        .unwrap_or(ms);
    let s = now.saturating_sub(ms) / 1000;
    match s {
        0..=59 => format!("{s} s ago"),
        60..=5399 => format!("{} min ago", s / 60),
        5400..=172_799 => format!("{:.1} h ago", s as f64 / 3600.0),
        _ => format!("{} days ago", s / 86400),
    }
}

impl StatesWindow {
    /// Open the window on `folder` (None: the case's output folder).
    pub fn show_folder(&mut self, folder: Option<PathBuf>) {
        self.open = true;
        self.folder = folder;
        self.listed = None;
    }

    /// Read the last moment that run `run` of the case saved, also with the window closed.
    pub fn open_run(&mut self, ctx: &egui::Context, s: &Session, run: u32) -> Result<(), String> {
        let folder = s.output_dir();
        let st = states::pick(&states::list(&folder)?, Some(run), None, None)?.clone();
        self.start_loading(ctx, st, folder, s.case.clone());
        Ok(())
    }

    /// Whether a state is being read.
    pub fn busy(&self) -> bool {
        self.loading.is_some()
    }

    pub fn show(&mut self, ctx: &egui::Context, s: &mut Session, running: bool) -> Asked {
        let mut out = Asked::default();
        self.poll(s, &mut out);
        if !self.open {
            return out;
        }
        let folder = self.folder.clone().unwrap_or_else(|| s.output_dir());
        // runs go on writing: list again every three seconds while the window is open
        if self.listed.is_none_or(|t| t.elapsed().as_secs_f64() > 3.0) {
            self.listing = Some(states::list(&folder));
            self.listed = Some(std::time::Instant::now());
        }
        ctx.request_repaint_after(std::time::Duration::from_secs(1));
        let own = self.folder.is_none() || self.folder.as_deref() == Some(s.output_dir().as_path());
        let mut open_it: Option<SavedState> = None;
        let mut export = None;
        let mut resume = None;
        let mut close = false;
        let mut window_open = self.open;
        crate::modal::window(ctx, "Saved states").open(&mut window_open).default_size([700.0, 420.0]).show(ctx, |ui| {
            ui.label("Every moment the runs saved, the newest first. Open shows one in the field scenes and only reads its files, so a run that is still going is not disturbed. Continue starts a new run from there. (STAR-CCM+: the simulation files of Auto Save; solution history)");
            ui.horizontal(|ui| {
                ui.label("Folder:");
                ui.monospace(folder.display().to_string());
            });
            ui.horizontal(|ui| {
                if ui.add_enabled(!own, egui::Button::new("This case's runs")).clicked() {
                    self.show_folder(None);
                }
                if ui.button("Other folder…").on_hover_text("A run's folder, another case's output folder, or a program's output folder with restart/ and mesh.vtu (such as the KCS example's)").clicked() {
                    if let Some(p) = rfd::FileDialog::new().set_directory(&folder).pick_folder() {
                        self.show_folder(Some(p));
                    }
                }
                if ui.button("Refresh").clicked() {
                    self.listed = None;
                }
            });
            if let Some(o) = &s.opened {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(format!("Showing {} (read-only)", o.state.describe())).strong());
                    if ui.button("Close").on_hover_text("Show the run's own fields again").clicked() {
                        close = true;
                    }
                });
            }
            if let Some(l) = &self.loading {
                ui.horizontal(|ui| {
                    ui.spinner();
                    let note = l.note.lock().map(|n| n.clone()).unwrap_or_default();
                    ui.label(format!("opening {} ({:.0} s): {note}", l.state.describe(), l.since.elapsed().as_secs_f64()));
                });
            }
            ui.separator();
            let l = match &self.listing {
                Some(Ok(l)) => l,
                Some(Err(e)) => {
                    ui.weak(e);
                    return;
                }
                None => return,
            };
            if l.running() {
                ui.colored_label(crate::preflight::OK, "A run is still going: new saved states appear here as it writes them.");
            }
            let mesh_note = l.mesh.as_ref().map(|m| format!("Restart files and .vtu files open on the mesh in {}; a large one is read once (minutes), then kept in a faster form.", m.display()));
            if let Some(n) = mesh_note {
                ui.weak(n);
            }
            egui::ScrollArea::vertical().show(ui, |ui| {
                egui::Grid::new("saved_states").num_columns(5).striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
                    for h in ["Run", "Moment", "Size", "Saved", ""] {
                        ui.strong(h);
                    }
                    ui.end_row();
                    for m in moments(&l.states).iter().rev() {
                        let st = m.open;
                        let state = st.run.and_then(|r| l.runs.iter().find(|x| x.run == r)).map(|x| x.state.as_str()).unwrap_or("");
                        let run = st.run.map(|r| r.to_string()).unwrap_or_else(|| "–".into());
                        let r = ui.label(if state == "running" { format!("{run} (running)") } else { run });
                        r.on_hover_text(m.files());
                        ui.label(st.moment());
                        ui.label(size(m.bytes));
                        ui.label(ago(st.saved_ms));
                        ui.horizontal(|ui| {
                            let is_open = s.opened.as_ref().is_some_and(|o| o.state.file == st.file || m.restart.is_some_and(|r| o.state.file == r.file));
                            if ui.add_enabled(self.loading.is_none() && !is_open, egui::Button::new("Open").small()).on_hover_text("Show this moment in the field scenes (read-only)").clicked() {
                                open_it = Some(st.clone());
                            }
                            if ui.small_button("Export for ParaView…").on_hover_text("Write this moment's flow field for ParaView (.vtu), or every saved step of its run as a time series").clicked() {
                                export = Some((st.clone(), folder.clone(), own));
                            }
                            if let Some(st) = m.restart {
                                if own {
                                    let tip = "Continue the run from this restart file: a new run that starts here (raise the stopping criteria first to run longer)";
                                    if ui.add_enabled(!running, egui::Button::new("Continue").small()).on_hover_text(tip).on_disabled_hover_text("A run is going").clicked() {
                                        resume = Some(st.file.clone());
                                    }
                                } else if ui
                                    .small_button("Copy --resume")
                                    .on_hover_text(format!("This folder belongs to another case or program: continue it there. Copies: --resume \"{}\"", st.file.display()))
                                    .clicked()
                                {
                                    ui.ctx().copy_text(format!("--resume \"{}\"", st.file.display()));
                                    out.log.push((false, "copied the --resume argument; add it to the program's command line".into()));
                                }
                            }
                        });
                        ui.end_row();
                    }
                });
            });
        });
        self.open = window_open;
        if close {
            s.opened = None;
            out.closed = true;
            out.log.push((
                false,
                "closed the saved state: the scenes show the run's own fields".into(),
            ));
        }
        if let Some(st) = open_it {
            self.start_loading(ctx, st, folder, s.case.clone());
        }
        out.resume = resume;
        out.export = export;
        out
    }

    /// Read `state` on a thread of its own. `case` is the open case: it gives the reference values
    /// (for the pressure coefficient and the like) that the state's run did not keep.
    fn start_loading(&mut self, ctx: &egui::Context, state: SavedState, folder: PathBuf, case: Case) {
        let (tx, rx) = channel();
        let note = Arc::new(Mutex::new(String::from("reading")));
        let (n, st, ctx) = (note.clone(), state.clone(), ctx.clone());
        std::thread::Builder::new()
            .name("open saved state".into())
            .spawn(move || {
                let say = |m: &str| {
                    if let Ok(mut x) = n.lock() {
                        *x = m.to_string();
                    }
                    ctx.request_repaint();
                };
                let _ = tx.send(guard::attempt(|| states::load(&st, Some(&case), &say).map(|set| (set, states::reference_warning(&st, Some(&case))))));
                ctx.request_repaint();
            })
            .expect("saved state thread");
        self.loading = Some(Loading {
            state,
            folder,
            rx,
            note,
            since: std::time::Instant::now(),
        });
    }

    /// Take a state that has been read (every frame, also with the window closed).
    fn poll(&mut self, s: &mut Session, out: &mut Asked) {
        let Some(l) = &self.loading else { return };
        match l.rx.try_recv() {
            Ok(Ok((set, warning))) => {
                let set = Arc::new(set);
                out.log.push((false, format!("opened {} (read-only): the field scenes show it; File > Saved states… closes it", l.state.describe())));
                out.log.extend(warning.map(|w| (false, w)));
                s.opened = Some(fluidcraft_api::session::OpenedState {
                    state: l.state.clone(),
                    folder: l.folder.clone(),
                    fields: set.clone(),
                });
                out.opened = Some(set);
                self.loading = None;
            }
            Ok(Err(e)) => {
                out.log
                    .push((true, format!("cannot open {}: {e}", l.state.describe())));
                self.loading = None;
            }
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                out.log
                    .push((true, "opening the saved state failed".into()));
                self.loading = None;
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_moment_is_listed_once_with_all_it_has() {
        let state = |run: u32, step: u64, kind: StateKind| SavedState {
            run: Some(run),
            step: Some(step),
            time: step as f64,
            steady: true,
            kind,
            file: format!("{run}/{step}.{}", kind.label()).into(),
            bytes: 100,
            saved_ms: 0,
        };
        let (fields, restart) = (StateKind::Fields, StateKind::Restart);
        // the end of a run has both files, and on its way it saved one kind or the other
        let states = [state(1, 200, restart), state(1, 200, fields), state(2, 100, fields), state(2, 150, restart), state(2, 200, fields), state(2, 200, restart)];
        let listed: Vec<_> = moments(&states).iter().map(|m| (m.open.run.unwrap(), m.open.moment(), m.open.kind, m.restart.is_some(), m.bytes)).collect();
        let at = |run: u32, n: u64, kind: StateKind, goes_on: bool, bytes: u64| (run, format!("iteration {n}"), kind, goes_on, bytes);
        assert_eq!(listed, [at(1, 200, fields, true, 200), at(2, 100, fields, false, 100), at(2, 150, restart, true, 100), at(2, 200, fields, true, 200)]);
        assert!(moments(&states)[0].files().contains("1/200.fields\nThe whole state of the solver"));
    }
}
