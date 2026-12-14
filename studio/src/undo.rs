// SPDX-License-Identifier: AGPL-3.0-or-later
//! Undo in Studio: the words of its hints and menus. Every change is a command and makes its own
//! undo point, labelled by the command layer (a settings field's edit is made a command when the
//! field is let go: see `edits.rs`).

use fluidcraft_api::Session;

/// What to add to "deleted …" so it says how to get it back: Ctrl+Z, or that undo waits until the
/// run stops (a step that changes more than a run takes as it goes).
pub fn hint(s: &Session) -> &'static str {
    if s.running() && !s.undo_is_live(false) {
        " (undo waits until the run stops)"
    } else {
        " (Ctrl+Z to undo)"
    }
}

/// Undo's or redo's label for a menu: short enough for one line.
pub fn short(label: &str) -> String {
    if label.chars().count() <= 60 {
        label.to_string()
    } else {
        label.chars().take(57).collect::<String>().trim_end().to_string() + "…"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deleting_says_how_to_get_it_back() {
        let s = Session::default();
        assert_eq!(hint(&s), " (Ctrl+Z to undo)");
        assert_eq!(short("delete report \"Drag\""), "delete report \"Drag\"");
        assert!(short(&"x".repeat(100)).ends_with('…'));
    }
}
