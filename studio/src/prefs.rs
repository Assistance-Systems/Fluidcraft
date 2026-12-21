// SPDX-License-Identifier: AGPL-3.0-or-later
//! Studio's own preferences, kept between sessions in eframe's storage (not in the case):
//! the mouse style of the 3D views, whether the description strip shows under the properties,
//! and which panels have their "More settings" open.

use crate::mouse::MouseStyle;
use crate::theme::Choice as Theme;
use serde_json::{json, Value};
use std::collections::BTreeSet;

/// The key the preferences are stored under.
pub const KEY: &str = "studio_prefs";

/// Layout of the side panels, independent of the scene split and the case.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Workspace {
    #[default]
    Model,
    Inspect,
    Focus,
}

impl Workspace {
    pub fn label(self) -> &'static str {
        match self {
            Self::Model => "Model",
            Self::Inspect => "Inspect",
            Self::Focus => "Focus",
        }
    }

    pub fn dock_right(self, width: f32) -> bool {
        self == Self::Inspect && width >= 1100.0
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Prefs {
    pub workspace: Workspace,
    pub mouse: MouseStyle,
    /// Light, dark or as the computer (View > Theme).
    pub theme: Theme,
    /// The description strip under the properties (View > Description).
    pub description: bool,
    /// Whether the Output panel is open (else a line with its latest message).
    pub output_open: bool,
    /// Look for a newer release at start (Settings > Appearance).
    pub check_updates: bool,
    /// A version the user chose not to be reminded about.
    pub skipped_update: String,
    /// Panels (by kind) whose "More settings" is open.
    pub more_open: BTreeSet<String>,
}

impl Default for Prefs {
    fn default() -> Self {
        Prefs {
            workspace: Workspace::default(),
            mouse: MouseStyle::default(),
            theme: Theme::default(),
            description: true,
            output_open: false,
            check_updates: true,
            skipped_update: String::new(),
            more_open: BTreeSet::new(),
        }
    }
}

impl Prefs {
    /// The preferences from their stored text; anything unreadable gives the defaults.
    pub fn from_json(text: &str) -> Prefs {
        let j: Value = serde_json::from_str(text).unwrap_or_default();
        let d = Prefs::default();
        Prefs {
            workspace: match j["workspace"].as_str() {
                Some("inspect") => Workspace::Inspect,
                Some("focus") => Workspace::Focus,
                _ => Workspace::Model,
            },
            mouse: j["mouse"].as_str().and_then(MouseStyle::from_key).unwrap_or(d.mouse),
            theme: j["theme"].as_str().and_then(Theme::from_key).unwrap_or(d.theme),
            description: j["description"].as_bool().unwrap_or(d.description),
            output_open: j["output_open"].as_bool().unwrap_or(d.output_open),
            check_updates: j["check_updates"].as_bool().unwrap_or(d.check_updates),
            skipped_update: j["skipped_update"].as_str().unwrap_or("").to_string(),
            more_open: j["more_open"].as_array().into_iter().flatten().filter_map(|v| v.as_str().map(String::from)).collect(),
        }
    }

    pub fn to_json(&self) -> String {
        let workspace = match self.workspace {
            Workspace::Model => "model",
            Workspace::Inspect => "inspect",
            Workspace::Focus => "focus",
        };
        json!({"workspace": workspace, "mouse": self.mouse.key(), "theme": self.theme.key(), "description": self.description, "output_open": self.output_open, "check_updates": self.check_updates, "skipped_update": self.skipped_update, "more_open": self.more_open}).to_string()
    }

    pub fn load(storage: Option<&dyn eframe::Storage>) -> Prefs {
        let p = storage.and_then(|s| s.get_string(KEY)).map(|t| Prefs::from_json(&t)).unwrap_or_default();
        crate::mouse::set_style(p.mouse);
        p
    }

    pub fn store(&self, storage: &mut dyn eframe::Storage) {
        storage.set_string(KEY, self.to_json());
    }

    pub fn set_mouse(&mut self, s: MouseStyle) {
        self.mouse = s;
        crate::mouse::set_style(s);
    }

    pub fn more_is_open(&self, panel: &str) -> bool {
        self.more_open.contains(panel)
    }

    pub fn set_more(&mut self, panel: &str, open: bool) {
        if open {
            self.more_open.insert(panel.to_string());
        } else {
            self.more_open.remove(panel);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn workspace_fits_the_window_without_losing_the_preference() {
        assert_eq!(Prefs::from_json("{}").workspace, Workspace::Model);
        assert_eq!(Prefs::from_json(r#"{"workspace":"unknown"}"#).workspace, Workspace::Model);
        for workspace in [Workspace::Model, Workspace::Inspect, Workspace::Focus] {
            let p = Prefs { workspace, ..Prefs::default() };
            assert_eq!(Prefs::from_json(&p.to_json()), p);
            assert!(!workspace.dock_right(900.0));
            assert_eq!(workspace.dock_right(1100.0), workspace == Workspace::Inspect);
        }
    }

    #[test]
    fn preferences_round_trip_and_old_storage_gives_defaults() {
        let mut p = Prefs::default();
        assert!(p.description && p.mouse == MouseStyle::FluidCraft);
        p.set_mouse(MouseStyle::StarCcm);
        assert!(p.theme == Theme::Light && !p.output_open);
        p.theme = Theme::Dark;
        p.description = false;
        p.output_open = true;
        p.check_updates = false;
        p.skipped_update = "0.13.0".into();
        p.set_more("Mesh", true);
        let back = Prefs::from_json(&p.to_json());
        assert_eq!(back, p);
        assert!(back.more_is_open("Mesh") && !back.more_is_open("Solver"));
        assert_eq!(Prefs::from_json("nonsense"), Prefs::default());
        // a field a later version adds is not needed
        assert_eq!(Prefs::from_json("{\"description\":false}").mouse, MouseStyle::FluidCraft);
        p.set_more("Mesh", false);
        assert!(!p.more_is_open("Mesh"));
        crate::mouse::set_style(MouseStyle::FluidCraft);
    }
}
