// SPDX-License-Identifier: AGPL-3.0-or-later
//! Undo/redo and the journal. Every command that changes something is written to the journal
//! (what was asked, with which parameters, and how it went), so a person can see what they and
//! an agent did, save it as a script and play it back. Commands that change the case also leave
//! an undo point, labelled in plain words ([`crate::labels`]); undo restores the case, its file
//! and its part exactly, and never touches results or a running simulation.

use crate::session::Part;
use fluidcraft::case::Case;
use serde::Serialize;
use serde_json::Value;
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

/// Undo points kept; older ones are dropped.
pub const UNDO_DEPTH: usize = 200;
/// Journal entries kept in memory.
pub const JOURNAL_DEPTH: usize = 5000;

/// One command as it was run.
#[derive(Clone, Debug, Serialize)]
pub struct Entry {
    /// Running number in this session, from 1.
    pub seq: u64,
    /// Milliseconds since 1970 (UTC).
    pub at_ms: u64,
    pub command: String,
    pub params: Value,
    pub ok: bool,
    /// The error, when it failed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
    /// True when the command changed the case and can be undone.
    pub undoable: bool,
    /// Who asked: "user" (Studio, CLI), "agent" (MCP), "script".
    pub by: String,
    /// What it did, in plain words ("delete report \"Drag\""), for a command that can be undone.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub label: String,
}

/// The case as it was before a change.
#[derive(Clone, Debug)]
pub struct Snapshot {
    /// What the change was, in plain words: "delete report \"Drag\"". Empty for a change made
    /// outside the commands (a field in Studio): its label is then told from what differs.
    pub label: String,
    pub case: Case,
    pub case_path: Option<PathBuf>,
    /// Which of the session's cases it is (its runs go by it).
    pub case_no: u64,
    pub part: Option<Part>,
    /// When the change was made, milliseconds since 1970 (UTC); set when it becomes an undo point.
    pub at_ms: u64,
    /// Who made it ("user", "agent", "script", "job"); set when it becomes an undo point.
    pub by: String,
}

/// A step of the undo history, as Studio's Edit > History… lists it and `case.history` gives it.
#[derive(Clone, Debug, PartialEq)]
pub struct Step {
    /// What it did, in plain words.
    pub label: String,
    /// When, milliseconds since 1970 (UTC).
    pub at_ms: u64,
    /// Who: "user", "agent", "script" or "job".
    pub by: String,
    /// Taken back by Undo: Redo brings it back.
    pub undone: bool,
    /// How many steps of Redo (an undone step) or of Undo (a step done) bring the case to how it
    /// was right after this step; 0 for the latest step done, where the case is now.
    pub steps: usize,
}

#[derive(Default)]
pub struct History {
    entries: Vec<Entry>,
    undo: Vec<Snapshot>,
    redo: Vec<Snapshot>,
    next: u64,
    /// Who the next commands are from; front ends set it ("user" by default).
    pub by: String,
}

impl History {
    pub fn entries(&self) -> &[Entry] {
        &self.entries
    }

    pub fn can_undo(&self) -> Option<&str> {
        self.undo.last().map(|s| s.label.as_str())
    }

    pub fn can_redo(&self) -> Option<&str> {
        self.redo.last().map(|s| s.label.as_str())
    }

    /// How many steps can be undone.
    pub fn undo_steps(&self) -> usize {
        self.undo.len()
    }

    /// How many steps can be redone.
    pub fn redo_steps(&self) -> usize {
        self.redo.len()
    }

    /// The steps Undo and Redo go through, newest first: those undone (Redo brings back the last
    /// of them first), then those done (Undo takes back the first of them first). `current` is
    /// the case as it is now, which tells a field edit's words when it is the latest step.
    pub fn steps(&self, current: &Case) -> Vec<Step> {
        let (n, m) = (self.undo.len(), self.redo.len());
        let mut v = Vec::with_capacity(n + m);
        for (j, r) in self.redo.iter().enumerate() {
            // the case before an undone step is that of the one undone after it, or now
            let before = self.redo.get(j + 1).map_or(current, |x| &x.case);
            let label = if r.label.is_empty() { crate::labels::change(before, &r.case) } else { r.label.clone() };
            v.push(Step { label, at_ms: r.at_ms, by: r.by.clone(), undone: true, steps: m - j });
        }
        for (i, u) in self.undo.iter().enumerate().rev() {
            let after = self.undo.get(i + 1).map_or(current, |x| &x.case);
            let label = if u.label.is_empty() { crate::labels::change(&u.case, after) } else { u.label.clone() };
            v.push(Step { label, at_ms: u.at_ms, by: u.by.clone(), undone: false, steps: n - 1 - i });
        }
        v
    }

    /// The undo point undo (or redo, with `redo`) would restore.
    pub fn next(&self, redo: bool) -> Option<&Snapshot> {
        if redo {
            self.redo.last()
        } else {
            self.undo.last()
        }
    }

    /// What undo (or redo) would take back (or bring back), in plain words: the step's label, or
    /// for a change made outside the commands, what differs between it and `current`.
    pub fn label(&self, redo: bool, current: &Case) -> Option<String> {
        let s = self.next(redo)?;
        Some(match (s.label.is_empty(), redo) {
            (false, _) => s.label.clone(),
            (true, false) => crate::labels::change(&s.case, current),
            (true, true) => crate::labels::change(current, &s.case),
        })
    }

    /// Record a command. `before` is the state it changed (None when nothing changed).
    pub fn record(&mut self, command: &str, params: Value, error: Option<String>, before: Option<Snapshot>) {
        self.next += 1;
        let undoable = before.is_some();
        let label = before.as_ref().map(|b| b.label.clone()).unwrap_or_default();
        if let Some(b) = before {
            self.push_undo(b);
        }
        let (at_ms, by) = (now_ms(), self.who());
        self.entries.push(Entry { seq: self.next, at_ms, command: command.into(), params, ok: error.is_none(), error, undoable, by, label });
        if self.entries.len() > JOURNAL_DEPTH {
            self.entries.drain(..self.entries.len() - JOURNAL_DEPTH);
        }
    }

    /// Who the next commands are from: "user" unless a front end says otherwise.
    fn who(&self) -> String {
        if self.by.is_empty() {
            "user".to_string()
        } else {
            self.by.clone()
        }
    }

    /// Add an undo point for a change made outside the commands (e.g. a GUI field); clears redo.
    pub fn push_undo(&mut self, mut s: Snapshot) {
        // the step before ended where this one begins: a field edit's words are known now, so
        // the history lists them without comparing whole cases again
        if let Some(top) = self.undo.last_mut().filter(|t| t.label.is_empty()) {
            top.label = crate::labels::change(&top.case, &s.case);
        }
        s.at_ms = now_ms();
        s.by = self.who();
        self.undo.push(s);
        if self.undo.len() > UNDO_DEPTH {
            self.undo.remove(0);
        }
        self.redo.clear();
    }

    /// Swap `current` for the latest undo point. Returns the state to restore.
    pub fn undo(&mut self, current: Snapshot) -> Option<Snapshot> {
        let s = self.undo.pop()?;
        let label = if s.label.is_empty() { crate::labels::change(&s.case, &current.case) } else { s.label.clone() };
        self.redo.push(Snapshot { label, at_ms: s.at_ms, by: s.by.clone(), ..current });
        Some(s)
    }

    pub fn redo(&mut self, current: Snapshot) -> Option<Snapshot> {
        let s = self.redo.pop()?;
        self.undo.push(Snapshot { label: s.label.clone(), at_ms: s.at_ms, by: s.by.clone(), ..current });
        Some(s)
    }

    /// The successful, replayable commands as a script: one JSON object per line,
    /// `{"command": …, "params": …}`.
    pub fn script(&self, since: u64) -> String {
        self.script_without(since, &[], false)
    }

    /// Like [`History::script`], leaving out the commands whose sequence number lies in one of
    /// the `paused` ranges (first and last number, both included): a recording that was paused.
    /// With `comments` each command is preceded by a `#` line saying what it did in plain words.
    pub fn script_without(&self, since: u64, paused: &[[u64; 2]], comments: bool) -> String {
        let mut out = String::from("# FluidCraft script: one command per line; play it back with script.run\n");
        for e in self.entries.iter().filter(|e| e.ok && e.seq > since && replayable(&e.command) && !paused.iter().any(|r| (r[0]..=r[1]).contains(&e.seq))) {
            if comments {
                let what = if e.label.is_empty() { e.command.as_str() } else { e.label.as_str() };
                out.push_str(&format!("# {}\n", what.replace('\n', " ")));
            }
            out.push_str(&serde_json::json!({"command": e.command, "params": e.params}).to_string());
            out.push('\n');
        }
        out
    }

    /// The sequence number of the latest command, 0 before the first.
    pub fn last_seq(&self) -> u64 {
        self.next
    }
}

/// True when `a` and `b` differ only in what a running case takes as it goes: stopping criteria,
/// reports, plots (and how the residual plot normalises its residuals), scenes, derived parts,
/// field functions, tables and the solver's numerics (under-relaxation and the like, from its
/// next iteration), or in the Step count, which only the next Step reads. Studio lets such a
/// step be undone and redone during a run; any other step waits until the run stops.
pub fn live_change(a: &Case, b: &Case) -> bool {
    let mut x = a.clone();
    x.stopping = b.stopping.clone();
    x.reports = b.reports.clone();
    x.monitors = b.monitors.clone();
    x.tables = b.tables.clone();
    x.scenes = b.scenes.clone();
    x.derived_parts = b.derived_parts.clone();
    x.field_functions = b.field_functions.clone();
    x.tables = b.tables.clone();
    x.solver.numerics = b.solver.numerics.clone();
    x.solver.step_size = b.solver.step_size.clone();
    x.units = b.units.clone();
    x == *b
}

impl crate::Session {
    /// Whether undo (or redo, with `redo`) would change only what a running case takes as it goes
    /// (see [`live_change`]), so it can be done while a run goes.
    pub fn undo_is_live(&self, redo: bool) -> bool {
        self.live_steps(redo, 1) == 1
    }

    /// How many of the next `most` steps of undo (or redo) can be done while a run goes: those
    /// in a row from now that change only what a running case takes as it goes.
    pub fn live_steps(&self, redo: bool, most: usize) -> usize {
        let stack = if redo { &self.history.redo } else { &self.history.undo };
        let (mut case, mut path, mut part) = (&self.case, &self.case_path, &self.part);
        let mut n = 0;
        for s in stack.iter().rev().take(most) {
            if !(s.case_path == *path && s.part == *part && live_change(&s.case, case)) {
                break;
            }
            (case, path, part) = (&s.case, &s.case_path, &s.part);
            n += 1;
        }
        n
    }
}

/// Now, in milliseconds since 1970 (UTC).
fn now_ms() -> u64 {
    SystemTime::now().duration_since(UNIX_EPOCH).map(|d| d.as_millis() as u64).unwrap_or(0)
}

/// Commands that do not belong in a script (they act on the session's history itself).
pub fn replayable(id: &str) -> bool {
    !matches!(id, "case.undo" | "case.redo" | "script.run" | "journal.save") && !id.starts_with("recovery.")
}

/// Commands that are not written to the journal at all (a script's commands are written one by
/// one, so each can be undone).
pub fn journaled(id: &str, read_only: bool) -> bool {
    // units.set is a preference of the person (or the case's display), not a step to undo
    !read_only && !matches!(id, "case.undo" | "case.redo" | "journal.save" | "script.run" | "units.set")
}

/// Parse a script: JSON lines, `#` comments and blank lines skipped.
pub fn parse_script(text: &str) -> Result<Vec<(String, Value)>, String> {
    Ok(parse_script_numbered(text)?.into_iter().map(|(_, c, p)| (c, p)).collect())
}

/// Like [`parse_script`], each command with the number (from 1) of the line it is on.
pub fn parse_script_numbered(text: &str) -> Result<Vec<(usize, String, Value)>, String> {
    let mut v = vec![];
    for (n, line) in text.lines().enumerate() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let j: Value = serde_json::from_str(l).map_err(|e| format!("line {}: {e}", n + 1))?;
        let c = j.get("command").and_then(Value::as_str).ok_or_else(|| format!("line {}: no \"command\"", n + 1))?;
        v.push((n + 1, c.to_string(), j.get("params").cloned().unwrap_or(Value::Null)));
    }
    Ok(v)
}
