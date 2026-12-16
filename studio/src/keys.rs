// SPDX-License-Identifier: AGPL-3.0-or-later
//! Studio's keys in one table, [`KEYS`]: the key handler reads it, the menus show their keys from
//! it, and Help > Keyboard shortcuts lists it, so none of them can name another key than the one
//! that works. Ctrl is ⌘ on a Mac. A tree node's menu takes the keys of its entries from here by
//! their role; agents get the same words from `node.actions`, and a test holds the two equal.
//! Ctrl+C and Ctrl+V reach Studio as copy and paste events with the clipboard's text, so their
//! handler reads those, but the table still names them.
//!
//! Ctrl+S takes the keyboard from a field being typed in first, so the field takes its value,
//! and saves in the next frame ([`drop_focus`]).

use crate::nodeactions::Role;
use eframe::egui::{self, Key, KeyboardShortcut, Modifiers};

/// What a key does.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Do {
    NewCase,
    OpenCase,
    Save,
    SaveAs,
    Search,
    Find,
    WhatIsThis,
    Undo,
    Redo,
    Run,
    Step,
    /// Enter on a node: Edit or Open, what a double-click does.
    Default,
    Rename,
    Duplicate,
    Copy,
    Paste,
    /// Paste values: the clipboard's settings onto the selected object.
    PasteValues,
    Delete,
    SelectAll,
    /// Esc after several nodes were picked: the selected one alone again.
    SelectOne,
    Next,
    Previous,
    First,
    Last,
    Into,
    OutOf,
    OpenAll,
    CloseAll,
    /// The 3D view's Fit.
    Fit,
    /// The previous selection in the tree (also the mouse's back button).
    Back,
    /// The next selection in the tree (also the mouse's forward button).
    Forward,
    /// Settings: every preference of Studio.
    Settings,
}

/// Where a key works.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Place {
    /// Anywhere in the window, also while a field is being typed in.
    Anywhere,
    /// Anywhere but in a field being typed in.
    Window,
    /// On the node selected in the tree, outside fields.
    Node,
    /// In the tree, once a click in it (or Enter in its filter line) gave it the keyboard.
    Tree,
    /// In a 3D view, with the mouse over it.
    View,
}

impl Place {
    pub const ALL: [Place; 5] = [Place::Anywhere, Place::Window, Place::Node, Place::Tree, Place::View];

    pub fn title(self) -> &'static str {
        match self {
            Place::Anywhere => "Anywhere, also while typing in a field",
            Place::Window => "Outside fields",
            Place::Node => "On the node selected in the tree",
            Place::Tree => "In the tree, once a click in it gave it the keyboard",
            Place::View => "In a 3D view, with the mouse over it",
        }
    }
}

/// A row of the table.
pub struct Shortcut {
    pub what: Do,
    /// Its keys; menus show the first.
    pub keys: &'static [KeyboardShortcut],
    /// What it is called in the menus.
    pub name: &'static str,
    /// What it does, for Help > Keyboard shortcuts.
    pub does: &'static str,
    pub place: Place,
}

const fn k(m: Modifiers, key: Key) -> KeyboardShortcut {
    KeyboardShortcut::new(m, key)
}

const fn row(what: Do, keys: &'static [KeyboardShortcut], name: &'static str, does: &'static str, place: Place) -> Shortcut {
    Shortcut { what, keys, name, does, place }
}

const NONE: Modifiers = Modifiers::NONE;
const CTRL: Modifiers = Modifiers::COMMAND;
const CTRL_SHIFT: Modifiers = Modifiers::COMMAND.plus(Modifiers::SHIFT);
const ALT: Modifiers = Modifiers::ALT;

/// Every key of Studio.
pub const KEYS: &[Shortcut] = &[
    row(Do::NewCase, &[k(CTRL, Key::N)], "New case…", "start a case from a template, or an empty one", Place::Anywhere),
    row(Do::OpenCase, &[k(CTRL, Key::O)], "Open case…", "open a case file", Place::Anywhere),
    row(Do::Save, &[k(CTRL, Key::S)], "Save case", "write the case file; a field being typed in takes its value first", Place::Anywhere),
    row(Do::SaveAs, &[k(CTRL_SHIFT, Key::S)], "Save case as…", "write the case to another file and go on with that one", Place::Anywhere),
    row(Do::Search, &[k(CTRL, Key::K), k(CTRL_SHIFT, Key::P)], "Search…", "find any action, tree node or word", Place::Anywhere),
    row(Do::Settings, &[k(CTRL, Key::Comma)], "Settings…", "theme, mouse, layout, units and keys in one window", Place::Anywhere),
    row(Do::Find, &[k(CTRL, Key::F)], "Find in the tree", "filter the tree by words, problems or what you changed", Place::Anywhere),
    row(Do::WhatIsThis, &[k(NONE, Key::F1)], "What is this?", "the glossary on the field or word under the mouse, else on the selected node", Place::Anywhere),
    row(Do::Undo, &[k(CTRL, Key::Z)], "Undo", "take back the last change to the case", Place::Window),
    row(Do::Redo, &[k(CTRL, Key::Y), k(CTRL_SHIFT, Key::Z)], "Redo", "bring back what Undo took back", Place::Window),
    row(Do::Run, &[k(CTRL, Key::R)], "Run", "run, or go on with the solution, until the stopping criteria are met", Place::Window),
    row(Do::Step, &[k(CTRL, Key::T)], "Step", "run the Step count of iterations or time steps, whatever the criteria say", Place::Window),
    row(Do::Default, &[k(NONE, Key::Enter)], "Edit / Open", "show its properties, or open a plot or a scene as a tab", Place::Node),
    row(Do::Rename, &[k(NONE, Key::F2)], "Rename", "type a new name in the tree", Place::Node),
    row(Do::Duplicate, &[k(CTRL, Key::D)], "Duplicate", "a copy next to it, named … copy", Place::Node),
    row(Do::Copy, &[k(CTRL, Key::C)], "Copy", "put it on the clipboard, to paste in this case, another one or a text", Place::Node),
    row(Do::Paste, &[k(CTRL, Key::V)], "Paste", "add the objects on the clipboard, each in its own folder", Place::Node),
    row(Do::PasteValues, &[k(CTRL_SHIFT, Key::V)], "Paste values", "give it the settings of the object on the clipboard, but not its name or surfaces", Place::Node),
    row(Do::Delete, &[k(NONE, Key::Delete)], "Delete", "delete it; Undo brings it back", Place::Node),
    row(Do::SelectAll, &[k(CTRL, Key::A)], "Select all", "every node of its folder, to set what they share", Place::Node),
    row(Do::SelectOne, &[k(NONE, Key::Escape)], "Select one", "the selected node alone again, after several", Place::Node),
    row(Do::Next, &[k(NONE, Key::ArrowDown)], "Next node", "the node after it in the tree", Place::Tree),
    row(Do::Previous, &[k(NONE, Key::ArrowUp)], "Previous node", "the node before it in the tree", Place::Tree),
    row(Do::First, &[k(NONE, Key::Home)], "First node", "the first node of the tree", Place::Tree),
    row(Do::Last, &[k(NONE, Key::End)], "Last node", "the last node of the tree", Place::Tree),
    row(Do::Into, &[k(NONE, Key::ArrowRight)], "Into", "into a node that has nodes in it, opening it", Place::Tree),
    row(Do::OutOf, &[k(NONE, Key::ArrowLeft)], "Out of", "out of the node it is in, or closing an open one", Place::Tree),
    row(Do::OpenAll, &[k(CTRL, Key::ArrowRight)], "Open all", "open the node and every folder in it", Place::Tree),
    row(Do::CloseAll, &[k(CTRL, Key::ArrowLeft)], "Close all", "close the node and every folder in it", Place::Tree),
    row(Do::Fit, &[k(NONE, Key::F)], "Fit", "zoom and move the view so that everything in it shows", Place::View),
    row(Do::Back, &[k(ALT, Key::ArrowLeft)], "Back", "the previous selection in the tree; the mouse's back button does the same", Place::Window),
    row(Do::Forward, &[k(ALT, Key::ArrowRight)], "Forward", "the next selection in the tree; the mouse's forward button does the same", Place::Window),
];

/// What typed letters do in the tree, which no single key says.
pub const TREE_LETTERS: (&str, &str) = ("a letter", "the next node that starts with it; type a few quickly for a longer start");

/// The row of `d`.
pub fn of(d: Do) -> &'static Shortcut {
    KEYS.iter().find(|s| s.what == d).expect("every key has a row")
}

/// FluidCraft's words for two keys, as its menus and guide have always said them.
fn words(s: String) -> String {
    s.replace("Delete", "Del").replace("Escape", "Esc").replace("Comma", ",")
}

/// `k` as the menus show it: "Ctrl+S" (⌘S on a Mac), "Del".
pub fn format(ctx: &egui::Context, k: &KeyboardShortcut) -> String {
    words(ctx.format_shortcut(k))
}

/// `d`'s first key as the menus show it.
pub fn text(ctx: &egui::Context, d: Do) -> String {
    format(ctx, &of(d).keys[0])
}

/// `d`'s first key in words, as on Windows and Linux: for hover texts and what agents read.
pub fn plain(d: Do) -> String {
    words(of(d).keys[0].format(&egui::ModifierNames::NAMES, false))
}

/// The key of a node menu's entry of role `r`, if it has one.
pub fn of_role(r: Role) -> Option<Do> {
    Some(match r {
        Role::Default => Do::Default,
        Role::Rename => Do::Rename,
        Role::Duplicate => Do::Duplicate,
        Role::Copy => Do::Copy,
        Role::Paste => Do::Paste,
        Role::PasteValues => Do::PasteValues,
        Role::Delete => Do::Delete,
        Role::Help => Do::WhatIsThis,
        Role::New | Role::Kind => return None,
    })
}

/// Whether `e` is a press of `k`, with just its modifiers.
fn hit(e: &egui::Event, k: &KeyboardShortcut) -> bool {
    matches!(e, egui::Event::Key { key, pressed: true, modifiers, .. } if *key == k.logical_key && modifiers.matches_exact(k.modifiers))
}

/// Whether one of `d`'s keys was pressed this frame.
pub fn pressed(i: &egui::InputState, d: Do) -> bool {
    of(d).keys.iter().any(|k| i.events.iter().any(|e| hit(e, k)))
}

/// Whether one of `d`'s keys was pressed this frame, taking the press away so nothing else reads
/// it (Ctrl+F is no F for the 3D view).
pub fn consume(i: &mut egui::InputState, d: Do) -> bool {
    let mut any = false;
    for k in of(d).keys {
        while let Some(n) = i.events.iter().position(|e| hit(e, k)) {
            i.events.remove(n);
            any = true;
        }
    }
    any
}

/// Ctrl+S's first half: a field being typed in takes what was typed as it loses the keyboard, so
/// take the keyboard from it. `true` when a widget had it: the save then waits for the next frame,
/// when the field has handed its value over.
pub fn drop_focus(ctx: &egui::Context) -> bool {
    let typing = ctx.memory(|m| m.focused().is_some());
    if typing {
        ctx.memory_mut(|m| m.stop_text_input());
        ctx.request_repaint();
    }
    typing
}

/// Help > Keyboard shortcuts.
#[derive(Default)]
pub struct KeysWindow {
    pub open: bool,
}

impl KeysWindow {
    pub fn show(&mut self, ctx: &egui::Context) {
        let mut open = self.open;
        egui::Window::new("Keyboard shortcuts").open(&mut open).default_size([560.0, 520.0]).show(ctx, |ui| {
            egui::ScrollArea::vertical().auto_shrink([false, true]).show(ui, list);
        });
        self.open = open;
    }
}

/// Every key, grouped by where it works; in the Keyboard shortcuts window and on the Keyboard
/// page of Settings.
pub fn list(ui: &mut egui::Ui) {
    let ctx = ui.ctx().clone();
    let ctx = &ctx;
    {
        {
                for place in Place::ALL {
                    ui.strong(place.title());
                    egui::Grid::new(("keys", place.title())).num_columns(3).striped(true).spacing([14.0, 3.0]).show(ui, |ui| {
                        for s in KEYS.iter().filter(|s| s.place == place) {
                            let keys: Vec<String> = s.keys.iter().map(|k| format(ctx, k)).collect();
                            ui.monospace(keys.join(" or "));
                            ui.label(s.name);
                            ui.weak(s.does);
                            ui.end_row();
                        }
                        if place == Place::Tree {
                            ui.monospace(TREE_LETTERS.0);
                            ui.label("");
                            ui.weak(TREE_LETTERS.1);
                            ui.end_row();
                        }
                    });
                    ui.add_space(8.0);
                }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn press(key: Key, modifiers: Modifiers) -> egui::InputState {
        let mut i = egui::InputState::default();
        i.events.push(egui::Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers });
        i
    }

    #[test]
    fn every_key_does_one_thing_where_it_works() {
        // no two rows share a key in places that overlap (the node's keys work outside fields,
        // the tree's when it has the keyboard, which is outside fields too)
        let overlaps = |a: Place, b: Place| a == b || matches!((a, b), (Place::Anywhere, _) | (_, Place::Anywhere) | (Place::Window, Place::Node | Place::Tree) | (Place::Node | Place::Tree, Place::Window) | (Place::Node, Place::Tree) | (Place::Tree, Place::Node));
        for (i, a) in KEYS.iter().enumerate() {
            assert!(!a.keys.is_empty(), "{:?}", a.what);
            for b in &KEYS[i + 1..] {
                assert_ne!(a.what, b.what);
                if overlaps(a.place, b.place) {
                    assert!(a.keys.iter().all(|k| !b.keys.contains(k)), "{:?} and {:?} share a key", a.what, b.what);
                }
            }
        }
    }

    #[test]
    fn the_tree_and_its_nodes_have_their_keys() {
        let at = |d: Do| KEYS.iter().find(|r| r.what == d).unwrap_or_else(|| panic!("{d:?} has no row"));
        for (d, key) in [(Do::Next, Key::ArrowDown), (Do::Previous, Key::ArrowUp), (Do::First, Key::Home), (Do::Last, Key::End)] {
            assert_eq!(at(d).place, Place::Tree);
            assert!(pressed(&press(key, Modifiers::NONE), d));
        }
        for (d, key, m) in [
            (Do::Default, Key::Enter, Modifiers::NONE),
            (Do::Rename, Key::F2, Modifiers::NONE),
            (Do::Delete, Key::Delete, Modifiers::NONE),
            (Do::Copy, Key::C, CTRL),
            (Do::Paste, Key::V, CTRL),
            (Do::Duplicate, Key::D, CTRL),
        ] {
            assert_eq!(at(d).place, Place::Node);
            assert!(pressed(&press(key, m), d));
        }
    }

    #[test]
    fn keys_match_with_their_modifiers_only() {
        assert!(pressed(&press(Key::S, Modifiers::COMMAND), Do::Save));
        assert!(!pressed(&press(Key::S, Modifiers::COMMAND), Do::SaveAs));
        assert!(pressed(&press(Key::S, CTRL_SHIFT), Do::SaveAs));
        assert!(!pressed(&press(Key::S, CTRL_SHIFT), Do::Save), "Ctrl+Shift+S is Save as, not Save");
        assert!(pressed(&press(Key::Z, CTRL_SHIFT), Do::Redo));
        assert!(!pressed(&press(Key::Z, CTRL_SHIFT), Do::Undo));
        assert!(pressed(&press(Key::F2, Modifiers::NONE), Do::Rename));
        assert!(!pressed(&press(Key::F2, Modifiers::SHIFT), Do::Rename));
        let mut i = press(Key::F, Modifiers::COMMAND);
        assert!(consume(&mut i, Do::Find));
        assert!(!pressed(&i, Do::Find) && !pressed(&i, Do::Fit), "taken");
    }

    #[test]
    fn the_words_are_those_menus_and_agents_use() {
        assert_eq!(plain(Do::Save), "Ctrl+S");
        assert_eq!(plain(Do::SaveAs), "Ctrl+Shift+S");
        assert_eq!(plain(Do::Delete), "Del");
        assert_eq!(plain(Do::SelectOne), "Esc");
        // a node's menu shows its keys from the table; node.actions names the same
        let case = fluidcraft::case::Case::default();
        let st = fluidcraft_api::nodeactions::State::default();
        let mut seen = 0;
        let paths = [format!("reports/{}", case.reports.iter().next().unwrap().name), format!("plots/{}", case.monitors.iter().next().unwrap().name), format!("stopping/{}", case.stopping.iter().next().unwrap().name), "reports".to_string()];
        for path in &paths {
            for a in fluidcraft_api::nodeactions::actions(&case, path, st).unwrap() {
                if let (Some(s), Some(d)) = (a.shortcut, of_role(a.role)) {
                    assert_eq!(s, plain(d), "{path}: {}", a.label);
                    seen += 1;
                }
            }
        }
        assert!(seen >= 6, "{seen}");
    }

    #[test]
    fn ctrl_s_lets_the_field_being_typed_in_take_its_value_first() {
        use crate::quantity::{Num, Typed};
        let ctx = egui::Context::default();
        let id = egui::Id::unique("speed for ctrl+s");
        let frame = || {
            let mut got = None;
            let out = ctx.run_ui(egui::RawInput::default(), |ui| {
                got = Num::new(id, Some(10.0), "m/s", fluidcraft_case::units::Dim::VELOCITY).show(ui).typed;
            });
            out.drop_without_applying_deltas();
            got
        };
        assert!(!drop_focus(&ctx), "nothing has the keyboard: Ctrl+S saves at once");
        frame();
        ctx.memory_mut(|m| m.request_focus(id));
        frame();
        ctx.data_mut(|d| d.insert_temp(id, "72 km/h".to_string()));
        assert_eq!(frame(), None, "typing: nothing handed over yet");
        // Ctrl+S: the field loses the keyboard, hands its value over in the frame that follows,
        // and the save comes after it
        assert!(drop_focus(&ctx));
        assert!(matches!(frame(), Some(Typed::Value(v)) if (v - 20.0).abs() < 1e-9));
        assert!(!drop_focus(&ctx));
    }

    #[test]
    fn help_lists_every_key() {
        let ctx = egui::Context::default();
        let mut w = KeysWindow { open: true };
        let out = ctx.run_ui(egui::RawInput::default(), |ui| w.show(ui.ctx()));
        out.drop_without_applying_deltas();
        assert!(w.open);
        // the user guide's table names every key too
        let guide = include_str!("../../docs/user-guide.md");
        let at = guide.find("#### Keyboard shortcuts").expect("the guide has the table");
        let section = &guide[at..guide[at + 4..].find("\n#").map_or(guide.len(), |e| at + 4 + e)];
        for s in KEYS {
            for key in s.keys {
                let t = words(key.format(&egui::ModifierNames::NAMES, false));
                assert!(section.contains(&format!(" {t} ")), "the guide's table does not name {t} ({:?})", s.what);
            }
        }
    }
}
