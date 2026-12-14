// SPDX-License-Identifier: AGPL-3.0-or-later
//! Playing a macro a few commands at a time. `script.run` plays a whole script inside one call,
//! which is right for an agent; Studio plays a macro line by line between frames, so its window
//! stays alive, shows how far the play is and lets the user cancel between lines. Both parse
//! the script with [`crate::journal::parse_script_numbered`] and run each command through
//! [`crate::execute`], each as a step of its own that Undo takes back.

use crate::{execute, Session};
use serde_json::Value;

/// One command of a macro and the line of the file it is on.
#[derive(Clone, Debug)]
struct Line {
    line: usize,
    command: String,
    params: Value,
}

/// A command that failed: which line of the macro and why.
#[derive(Clone, Debug, PartialEq)]
pub struct Failure {
    /// How many commands had run (the failed one is this number + 1 of `of`).
    pub index: usize,
    /// The line of the macro file.
    pub line: usize,
    pub command: String,
    pub error: String,
}

impl Failure {
    /// "line 12 (value.set): no such field", as Studio says it.
    pub fn describe(&self) -> String {
        format!("line {} ({}): {}", self.line, self.command, self.error)
    }
}

/// What a call to [`Player::step`] ended with.
#[derive(Clone, Debug, PartialEq)]
pub enum Played {
    /// Lines are left.
    More,
    /// The last line ran.
    Done,
    /// A line failed; the play waits for [`Player::resume`] (Continue) or is dropped (Stop).
    Failed(Failure),
}

/// A macro being played.
#[derive(Clone, Debug)]
pub struct Player {
    lines: Vec<Line>,
    next: usize,
    ok: usize,
    failed: usize,
}

impl Player {
    /// Read a macro: JSON lines as `journal.save` writes them, `#` comments and blank lines
    /// skipped. A macro cannot run a script.
    pub fn parse(text: &str) -> Result<Player, String> {
        let lines: Vec<Line> = crate::journal::parse_script_numbered(text)?.into_iter().map(|(line, command, params)| Line { line, command, params }).collect();
        if let Some(l) = lines.iter().find(|l| l.command == "script.run") {
            return Err(format!("line {}: a macro cannot run another script", l.line));
        }
        Ok(Player { lines, next: 0, ok: 0, failed: 0 })
    }

    /// How many commands the macro has.
    pub fn len(&self) -> usize {
        self.lines.len()
    }

    pub fn is_empty(&self) -> bool {
        self.lines.is_empty()
    }

    /// How many commands have been run (or skipped after a failure) so far.
    pub fn position(&self) -> usize {
        self.next
    }

    /// How many ran well and how many failed.
    pub fn counts(&self) -> (usize, usize) {
        (self.ok, self.failed)
    }

    /// "Playing line 12 of 40": the command being played now, counting from 1.
    pub fn progress_text(&self) -> String {
        format!("Playing line {} of {}", (self.next + 1).min(self.lines.len()), self.lines.len())
    }

    /// Run up to `most` commands. Stops at the first that fails (that command counts as done:
    /// Continue goes on with the next) and says which and why.
    pub fn step(&mut self, s: &mut Session, most: usize) -> Played {
        let by = std::mem::replace(&mut s.history.by, "script".into());
        let mut out = Played::More;
        for _ in 0..most.max(1) {
            let Some(l) = self.lines.get(self.next).cloned() else { break };
            self.next += 1;
            match execute(s, &l.command, l.params) {
                Ok(_) => self.ok += 1,
                Err(e) => {
                    self.failed += 1;
                    out = Played::Failed(Failure { index: self.next - 1, line: l.line, command: l.command, error: e.message });
                    break;
                }
            }
        }
        s.history.by = by;
        match out {
            Played::More if self.next >= self.lines.len() => Played::Done,
            other => other,
        }
    }

    /// Whether every line has been run.
    pub fn finished(&self) -> bool {
        self.next >= self.lines.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn text() -> String {
        let l = |c: &str, p: Value| format!("{}\n", json!({"command": c, "params": p}));
        format!("# a macro\n{}\n{}{}{}", l("case.set", json!({"speed": 12.0})), l("case.set", json!({"speed": "fast"})), l("case.set", json!({"speed": 14.0})), l("case.get", json!({})))
    }

    #[test]
    fn plays_a_few_lines_at_a_time_and_waits_at_a_failure() {
        let mut p = Player::parse(&text()).unwrap();
        assert_eq!(p.len(), 4);
        assert_eq!(p.progress_text(), "Playing line 1 of 4");
        let mut s = Session::default();
        assert_eq!(p.step(&mut s, 1), Played::More);
        assert_eq!(s.case.tunnel.speed, 12.0);
        assert_eq!(p.progress_text(), "Playing line 2 of 4");
        // the second command fails: its line number is the file's (the comment is line 1)
        let Played::Failed(f) = p.step(&mut s, 3) else { panic!("should fail") };
        assert_eq!((f.index, f.line, f.command.as_str()), (1, 4, "case.set"));
        assert!(f.describe().starts_with("line 4 (case.set): "), "{}", f.describe());
        // Continue: the rest runs
        assert_eq!(p.step(&mut s, 5), Played::Done);
        assert!(p.finished());
        assert_eq!((s.case.tunnel.speed, p.counts()), (14.0, (3, 1)));
        // each command that changes something is a step of its own, a read is not journaled
        assert_eq!(s.history.entries().iter().filter(|e| e.by == "script").count(), 3);
        assert_eq!(s.history.by, "");
    }

    #[test]
    fn a_macro_cannot_run_a_script_and_bad_lines_say_where() {
        let e = Player::parse("{\"command\": \"script.run\", \"params\": {}}").unwrap_err();
        assert!(e.contains("line 1"), "{e}");
        assert!(Player::parse("# x\nnot json").unwrap_err().starts_with("line 2"));
        assert!(Player::parse("# nothing\n").unwrap().is_empty());
    }
}
