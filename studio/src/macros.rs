// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tools > Macro: recording the commands you do and playing them again. A recording remembers
//! the journal's sequence number when it starts, leaves out the stretches that were paused, and
//! is saved with `journal.save {since, paused}`; a macro is played a few lines per frame by
//! [`fluidcraft_api::macros::Player`], so the window stays alive and Cancel works between lines.
//! The ten macros played or saved last are kept between sessions, like the recent cases.

use fluidcraft_api::journal::Entry;
use fluidcraft_api::macros::{Failure, Player};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};

/// The extension of a macro file.
pub const EXT: &str = "fcj";
/// The key the recent macros are stored under.
pub const KEY: &str = "recent_macros";
/// How many macros the list keeps.
pub const MAX: usize = 10;
/// How many lines a frame plays.
pub const LINES_PER_FRAME: usize = 2;

/// A recording that is going on.
#[derive(Clone, Debug, PartialEq)]
pub struct Recorder {
    /// The journal's sequence number when it began: commands after it are recorded.
    start: u64,
    /// Stretches of the journal left out (first and last sequence number, both included).
    paused: Vec<[u64; 2]>,
    /// The sequence number a pause began at (the first command it leaves out).
    pause_from: Option<u64>,
    /// The latest journal entry written to the Output window.
    logged: u64,
}

impl Recorder {
    /// Start recording after the command numbered `last_seq`.
    pub fn start(last_seq: u64) -> Recorder {
        Recorder { start: last_seq, paused: vec![], pause_from: None, logged: last_seq }
    }

    pub fn is_paused(&self) -> bool {
        self.pause_from.is_some()
    }

    /// Stop recording commands from now on (the journal is at `last_seq`).
    pub fn pause(&mut self, last_seq: u64) {
        self.pause_from.get_or_insert(last_seq + 1);
    }

    /// Record again from now on.
    pub fn resume(&mut self, last_seq: u64) {
        if let Some(from) = self.pause_from.take().filter(|f| *f <= last_seq) {
            self.paused.push([from, last_seq]);
        }
    }

    /// The `journal.save` parameters for what was recorded so far, with the pause that is
    /// still going on closed at `last_seq`.
    pub fn save_params(&self, last_seq: u64, path: &Path) -> Value {
        let mut r = self.clone();
        r.resume(last_seq);
        json!({ "path": path, "since": r.start, "paused": r.paused, "comments": true })
    }

    /// The Output lines for commands that came to the journal since the last call: what each
    /// recorded command did, in plain words. Commands of a pause, failed ones and those a macro
    /// does not hold are not written.
    pub fn new_lines(&mut self, entries: &[Entry]) -> Vec<String> {
        let from = self.pause_from;
        let lines = entries
            .iter()
            .filter(|e| e.seq > self.logged && e.ok && fluidcraft_api::journal::replayable(&e.command) && !from.is_some_and(|f| e.seq >= f))
            .map(|e| format!("Macro: recorded {}", if e.label.is_empty() { &e.command } else { &e.label }))
            .collect();
        if let Some(last) = entries.last() {
            self.logged = self.logged.max(last.seq);
        }
        lines
    }
}

/// A macro being played, and the line that failed when the play waits for Continue or Stop.
pub struct Playing {
    pub name: String,
    pub player: Player,
    pub failure: Option<Failure>,
}

/// The macros played or saved last, newest first.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RecentMacros {
    paths: Vec<PathBuf>,
}

impl RecentMacros {
    pub fn from_json(text: &str) -> RecentMacros {
        let stored: Vec<PathBuf> = serde_json::from_str(text).unwrap_or_default();
        let mut r = RecentMacros::default();
        for p in stored.iter().rev() {
            r.push(p);
        }
        r
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string(&self.paths).unwrap_or_else(|_| "[]".into())
    }

    /// Put `p` first (moving it when it is in the list already); the oldest beyond [`MAX`] drop off.
    pub fn push(&mut self, p: &Path) {
        let p = std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf());
        self.paths.retain(|q| *q != p);
        self.paths.insert(0, p);
        self.paths.truncate(MAX);
    }

    pub fn remove(&mut self, p: &Path) {
        self.paths.retain(|q| q != p);
    }

    pub fn is_empty(&self) -> bool {
        self.paths.is_empty()
    }

    /// Each macro and whether its file is still there (a missing one stays, greyed).
    pub fn entries(&self) -> Vec<(PathBuf, bool)> {
        self.paths.iter().map(|p| (p.clone(), p.is_file())).collect()
    }

    pub fn load(storage: Option<&dyn eframe::Storage>) -> RecentMacros {
        storage.and_then(|s| s.get_string(KEY)).map(|t| RecentMacros::from_json(&t)).unwrap_or_default()
    }

    pub fn store(&self, storage: &mut dyn eframe::Storage) {
        storage.set_string(KEY, self.to_json());
    }
}

/// The name a save dialog offers for a macro.
pub fn default_name() -> String {
    format!("macro.{EXT}")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entry(seq: u64, command: &str, ok: bool) -> Entry {
        Entry { seq, at_ms: 0, command: command.into(), params: json!({}), ok, error: None, undoable: ok, by: "user".into(), label: String::new() }
    }

    #[test]
    fn a_recording_leaves_out_its_paused_stretches() {
        let mut r = Recorder::start(5);
        r.pause(7);
        assert!(r.is_paused());
        r.resume(9);
        r.pause(11);
        // still paused at the end: the pause runs to the latest command
        let p = r.save_params(14, Path::new("m.fcj"));
        assert_eq!((p["since"].as_u64(), p["paused"].clone(), p["comments"].clone()), (Some(5), json!([[8, 9], [12, 14]]), json!(true)));
        // a pause with nothing done in it leaves nothing out
        let mut q = Recorder::start(0);
        q.pause(3);
        q.resume(3);
        assert_eq!(q.save_params(3, Path::new("m.fcj"))["paused"], json!([]));
    }

    #[test]
    fn the_output_gets_each_recorded_line_once_and_none_of_a_pause() {
        let mut r = Recorder::start(1);
        let mut j = vec![entry(1, "case.set", true), entry(2, "report.add", true), entry(3, "report.add", false), entry(4, "case.undo", true)];
        assert_eq!(r.new_lines(&j), ["Macro: recorded report.add"]);
        assert!(r.new_lines(&j).is_empty());
        r.pause(4);
        j.push(entry(5, "case.set", true));
        assert!(r.new_lines(&j).is_empty());
        r.resume(5);
        j.push(entry(6, "case.set", true));
        assert_eq!(r.new_lines(&j).len(), 1);
        assert!(crate::outlog::Filter::Macro.shows(false, "Macro: recorded report.add"));
    }

    #[test]
    fn the_recent_macros_keep_ten_newest_first() {
        let mut r = RecentMacros::default();
        for i in 0..12 {
            r.push(Path::new(&format!("/tmp/m{i}.fcj")));
        }
        r.push(Path::new("/tmp/m5.fcj"));
        let names: Vec<String> = r.entries().iter().map(|e| e.0.file_name().unwrap().to_string_lossy().into_owned()).collect();
        assert_eq!(names.len(), MAX);
        assert_eq!((names[0].as_str(), names[1].as_str()), ("m5.fcj", "m11.fcj"));
        assert_eq!(RecentMacros::from_json(&r.to_json()), r);
        assert!(RecentMacros::from_json("nope").is_empty());
    }
}
