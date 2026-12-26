// SPDX-License-Identifier: AGPL-3.0-or-later
//! The newest stored run of a case opened again: its plots and Report values show it until the
//! case runs, as STAR-CCM+ and Fluent show a saved simulation's monitors. Looked for at most
//! every 2 seconds, and read again only when its files change (a run another program is still
//! writing goes on growing). Its values are those the case's reports ask for now: one of a plane that
//! was moved since, or of a point added since, is worked out from the fields the run saved.

use eframe::egui;
use fluidcraft_api::report::StoredRun;
use fluidcraft_api::surface_reports::Slot;
use fluidcraft_api::Session;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{channel, Receiver, TryRecvError};
use std::time::{Duration, Instant, SystemTime};

/// The files of a run folder that the plots and Report values read.
const FILES: [&str; 4] = ["run.json", "samples.csv", "reports.csv", fluidcraft_case::results::RESIDUALS];

/// The size and time of each of [`FILES`] when the run was read.
type Stamp = Vec<Option<(u64, SystemTime)>>;

fn stamp(dir: &Path) -> Stamp {
    FILES.iter().map(|f| std::fs::metadata(dir.join(f)).ok().map(|m| (m.len(), m.modified().unwrap_or(SystemTime::UNIX_EPOCH)))).collect()
}

#[derive(Default)]
pub struct StoredRuns {
    shown: Option<Shown>,
    looked: Option<Instant>,
}

/// The run shown.
struct Shown {
    folder: PathBuf,
    /// Its files when it was read.
    stamp: Stamp,
    run: StoredRun,
    /// The case that its values are read for ([`Session::revision`]).
    read_for: Option<u64>,
    /// The values it lacked, being worked out from the fields it saved.
    coming: Option<Receiver<Vec<(Slot, f64)>>>,
}

impl Shown {
    /// Read its values as the case's reports ask for them now. Those it lacks are worked out beside
    /// the window, which reading the fields of a large run would hold up.
    fn follow(&mut self, s: &Session, ctx: &egui::Context) {
        match self.coming.as_ref().map(|c| c.try_recv()) {
            Some(Err(TryRecvError::Empty)) => return,
            Some(Ok(values)) => {
                // (none: its fields cannot be read)
                if !values.is_empty() {
                    self.run.give(values);
                }
                self.coming = None;
            }
            Some(Err(TryRecvError::Disconnected)) => self.coming = None,
            None => {}
        }
        if self.read_for == Some(s.revision()) {
            return;
        }
        self.read_for = Some(s.revision());
        self.run.follow(&s.case);
        if let Some((lacking, file)) = self.run.lacking(&s.case) {
            let (tx, rx) = channel();
            let ctx = ctx.clone();
            std::thread::spawn(move || {
                let _ = tx.send(fluidcraft_api::fields::read_post(&file).map(|saved| lacking.from(&saved)).unwrap_or_default());
                ctx.request_repaint();
            });
            self.coming = Some(rx);
        }
    }
}

impl StoredRuns {
    /// Look for the case's newest stored run while the session reads it
    /// ([`Session::reads_stored_run`]: a case with a file and no run since it was opened);
    /// forget it once the session has a run of its own.
    pub fn poll(&mut self, s: &Session, ctx: &egui::Context) {
        if !s.reads_stored_run() {
            *self = StoredRuns::default();
            return;
        }
        if self.looked.is_none_or(|t| t.elapsed() >= Duration::from_secs(2)) {
            self.look(s);
        }
        if let Some(shown) = &mut self.shown {
            shown.follow(s, ctx);
        }
    }

    /// Read the newest run of the case, unless it is the one shown and has not changed.
    fn look(&mut self, s: &Session) {
        self.looked = Some(Instant::now());
        let Some((n, dir)) = s.newest_run() else {
            self.shown = None;
            return;
        };
        let now = stamp(&dir);
        if self.shown.as_ref().is_some_and(|x| x.folder == dir && x.stamp == now) {
            return;
        }
        self.shown = StoredRun::find(&s.output_dir(), Some(n)).ok().map(|run| Shown { folder: dir, stamp: now, run, read_for: None, coming: None });
    }

    /// The stored run the plots and Report values show, if any.
    pub fn get(&self) -> Option<&StoredRun> {
        self.shown.as_ref().map(|x| &x.run)
    }

    /// What the run shown is, over a plot: "Run 3, finished 2 h ago".
    pub fn label(st: &StoredRun) -> String {
        format!("Run {}, {}", st.manifest.run, StoredRuns::when(st))
    }

    /// How a stored run ended and when: "finished 2 h ago", "stopped 5 min ago", or for a run
    /// that never ended (or still goes) "started 3 h ago, not finished".
    pub fn when(st: &StoredRun) -> String {
        let m = &st.manifest;
        match m.finished_ms {
            Some(t) => format!("{} {}", m.state, crate::manage::ago(t)),
            None => format!("started {}, not finished", crate::manage::ago(m.started_ms)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// A case opened again shows its newest run, with its Report values; once it runs, its own
    /// run is shown instead.
    #[test]
    fn a_case_opened_again_shows_its_newest_run_until_it_runs() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-stored-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let stl = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
        let mut s = Session::default();
        let ok = |s: &mut Session, c: &str, p: serde_json::Value| fluidcraft_api::execute(s, c, p).unwrap_or_else(|e| panic!("{c}: {e}"));
        ok(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
        ok(&mut s, "case.set", json!({"speed": 1.0, "out": dir.join("out")}));
        ok(&mut s, "mesh.add", json!({"mesh": {"name": "Block", "type": "polyhedral", "source": "block", "cells": [8, 4, 4]}}));
        ok(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "laminar"}}));
        ok(&mut s, "solver.use_mesh", json!({"mesh": "Block"}));
        ok(&mut s, "physics.set", json!({"name": "Fluid", "time": "steady", "turbulence": "laminar"}));
        ok(&mut s, "object.set", json!({"kind": "stop", "name": "Maximum steps", "object": {"name": "Maximum steps", "type": "steps", "steps": 5}}));
        let case = dir.join("ball.fluidcraft.toml");
        ok(&mut s, "case.save", json!({ "path": case }));
        let (mut runs, ctx) = (StoredRuns::default(), egui::Context::default());
        runs.poll(&s, &ctx);
        assert!(runs.get().is_none(), "no run yet");
        ok(&mut s, "run.start", json!({}));
        ok(&mut s, "run.status", json!({"wait_s": 120, "until_end": true}));
        runs.poll(&s, &ctx);
        assert!(runs.get().is_none(), "the session's own run is shown, not a stored one");

        let mut t = Session::default();
        ok(&mut t, "case.open", json!({ "path": case }));
        runs.poll(&t, &ctx);
        let st = runs.get().expect("the newest stored run");
        assert_eq!((st.manifest.run, st.samples.len(), st.residuals.len()), (1, 5, 5));
        assert!(StoredRuns::label(st).starts_with("Run 1, finished ") && StoredRuns::label(st).ends_with(" ago"), "{}", StoredRuns::label(st));
        // its Report values: the run's own
        let rows = fluidcraft_api::report_table::stored_rows(&t, st);
        assert!(rows.iter().any(|r| r.source == "run 1" && r.latest.is_some()), "{rows:?}");
        // a point added now gets its value from the flow the run saved, a moment later
        ok(&mut t, "report.add", json!({"report": {"name": "In front", "type": "probe", "at": [-1.0, 0.1, 0.1], "quantity": "speed"}}));
        let value = |runs: &StoredRuns, t: &Session| {
            let rows = fluidcraft_api::report_table::stored_rows(t, runs.get().unwrap());
            rows.into_iter().find(|r| r.name == "In front").map(|r| (r.latest, r.pending)).unwrap()
        };
        runs.poll(&t, &ctx);
        assert_eq!(value(&runs, &t), (None, Some(fluidcraft_api::report_table::FROM_SOLUTION)));
        let given = runs.get().unwrap().given;
        for _ in 0..200 {
            std::thread::sleep(Duration::from_millis(20));
            runs.poll(&t, &ctx);
            if runs.get().unwrap().given > given {
                break;
            }
        }
        let (speed, waits) = value(&runs, &t);
        assert!(speed.is_some_and(|v| v > 0.0) && waits.is_none(), "{speed:?} {waits:?}");
        ok(&mut t, "run.start", json!({}));
        ok(&mut t, "run.status", json!({"wait_s": 120, "until_end": true}));
        runs.poll(&t, &ctx);
        assert!(runs.get().is_none(), "once it runs, its own run is shown");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
