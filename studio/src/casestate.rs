// SPDX-License-Identifier: AGPL-3.0-or-later
//! What Studio remembers of a case between sessions: its open tabs, the active tab, the
//! selected node, the open folders, the layout of the work area and the columns of its runs. Kept per case file in Studio's
//! storage (not in the case file, so the case stays clean and is no unsaved change). Reopening the
//! case brings it back and skips objects that no longer exist.

use crate::layout::Layout;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::Path;

/// The key the states are stored under.
pub const KEY: &str = "case_views";
/// How many cases are remembered (the least recently used go first).
pub const MAX: usize = 40;

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct CaseView {
    /// The open tabs, as tree paths.
    pub tabs: Vec<String>,
    /// The active tab (index into `tabs`).
    pub active: usize,
    /// The selected node, as a tree path (empty: none).
    pub selected: String,
    /// The folders' states (see [`crate::folds`]) and the last Expand all / Collapse all.
    pub folds: BTreeMap<String, bool>,
    pub fold_mode: Option<bool>,
    pub layout: Layout,
    /// The reports that have a column in the Runs tab, where the user picked them.
    pub runs: Option<Vec<String>>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ViewStates {
    /// Newest first.
    entries: Vec<(String, CaseView)>,
}

/// The key of a case file.
pub fn key_of(path: &Path) -> String {
    std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf()).display().to_string()
}

impl ViewStates {
    /// From the stored text; anything unreadable gives an empty set.
    pub fn from_json(text: &str) -> ViewStates {
        let entries: Vec<(String, CaseView)> = serde_json::from_str(text).unwrap_or_default();
        ViewStates { entries: entries.into_iter().take(MAX).collect() }
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string(&self.entries).unwrap_or_else(|_| "[]".into())
    }

    pub fn get(&self, case: &Path) -> Option<&CaseView> {
        let k = key_of(case);
        self.entries.iter().find(|(p, _)| *p == k).map(|(_, v)| v)
    }

    /// Remember the state of `case`, newest first.
    pub fn put(&mut self, case: &Path, v: CaseView) {
        let k = key_of(case);
        if self.entries.first().is_some_and(|(p, old)| *p == k && *old == v) {
            return;
        }
        self.entries.retain(|(p, _)| *p != k);
        self.entries.insert(0, (k, v));
        self.entries.truncate(MAX);
    }

    pub fn load(storage: Option<&dyn eframe::Storage>) -> ViewStates {
        storage.and_then(|s| s.get_string(KEY)).map(|t| ViewStates::from_json(&t)).unwrap_or_default()
    }

    pub fn store(&self, storage: &mut dyn eframe::Storage) {
        storage.set_string(KEY, self.to_json());
    }
}

impl CaseView {
    /// The tabs to open again: those whose path `resolve` still finds, and the index of the active
    /// one among them (the nearest one before it when it is gone).
    pub fn tabs_found<T>(&self, resolve: impl Fn(&str) -> Option<T>) -> (Vec<(String, T)>, usize) {
        let mut found = vec![];
        let mut active = 0;
        for (i, p) in self.tabs.iter().enumerate() {
            if let Some(t) = resolve(p) {
                if i <= self.active {
                    active = found.len();
                }
                found.push((p.clone(), t));
            }
        }
        (found, active)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::layout::Preset;
    use std::path::PathBuf;

    fn view(sel: &str) -> CaseView {
        let mut layout = Layout::default();
        layout.set_preset(Preset::SideBySide, &["scenes/A".to_string(), "plots/B".to_string()]);
        layout.link_cameras = true;
        let mut folds = BTreeMap::new();
        folds.insert("\"regions\"".to_string(), false);
        CaseView { tabs: vec!["scenes/A".into(), "plots/B".into()], active: 1, selected: sel.into(), folds, fold_mode: Some(true), layout, runs: Some(vec!["Drag force".into()]) }
    }

    #[test]
    fn round_trip_through_storage_text() {
        let mut s = ViewStates::default();
        s.put(&PathBuf::from("/cases/a.fluidcraft.toml"), view("regions/R/Inlet"));
        s.put(&PathBuf::from("/cases/b.fluidcraft.toml"), view("solvers/solver"));
        let back = ViewStates::from_json(&s.to_json());
        assert_eq!(back, s);
        assert_eq!(back.get(&PathBuf::from("/cases/a.fluidcraft.toml")), Some(&view("regions/R/Inlet")));
        assert_eq!(back.get(&PathBuf::from("/cases/none.toml")), None);
    }

    #[test]
    fn put_replaces_and_moves_first() {
        let mut s = ViewStates::default();
        let (a, b) = (PathBuf::from("/a.toml"), PathBuf::from("/b.toml"));
        s.put(&a, view("x"));
        s.put(&b, view("y"));
        s.put(&a, view("z"));
        assert_eq!(s.entries.len(), 2);
        assert_eq!(s.entries[0].0, key_of(&a));
        assert_eq!(s.get(&a).unwrap().selected, "z");
    }

    #[test]
    fn keeps_the_last_cases_only() {
        let mut s = ViewStates::default();
        for i in 0..MAX + 5 {
            s.put(&PathBuf::from(format!("/c{i}.toml")), view("x"));
        }
        assert_eq!(s.entries.len(), MAX);
        assert!(s.get(&PathBuf::from("/c0.toml")).is_none());
    }

    #[test]
    fn unreadable_text_is_an_empty_set() {
        assert_eq!(ViewStates::from_json("not json"), ViewStates::default());
        // an older or partial entry still reads
        // the key as this platform writes it ("/a.toml" is C:\a.toml on Windows)
        let key = key_of(&PathBuf::from("/a.toml"));
        let s = ViewStates::from_json(&serde_json::json!([[key, {"tabs": ["scenes/A"]}]]).to_string());
        assert_eq!(s.get(&PathBuf::from("/a.toml")).unwrap().tabs, vec!["scenes/A".to_string()]);
    }

    #[test]
    fn tabs_that_are_gone_are_skipped() {
        let v = CaseView { tabs: vec!["a".into(), "b".into(), "c".into()], active: 1, ..Default::default() };
        let (found, active) = v.tabs_found(|p| (p != "b").then(|| p.to_string()));
        assert_eq!(found.iter().map(|(p, _)| p.as_str()).collect::<Vec<_>>(), vec!["a", "c"]);
        assert_eq!(active, 0);
        let (found, active) = v.tabs_found(|p| Some(p.to_string()));
        assert_eq!((found.len(), active), (3, 1));
        let (found, active) = v.tabs_found(|_| None::<u8>);
        assert_eq!((found.len(), active), (0, 0));
    }
}
