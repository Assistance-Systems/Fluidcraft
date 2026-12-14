// SPDX-License-Identifier: AGPL-3.0-or-later
//! Which folders of the tree are open, per case: Expand all, Collapse all, and the open state
//! kept with the case's view state ([`crate::casestate`]). View state only.
//!
//! The tree draws its folders as egui collapsing headers, which start from a default and then
//! keep their own state under an id. A new `generation` in the id gives every folder a fresh
//! start, so "Expand all" and "Collapse all" and a restored case only need to change the default
//! the folders start from: the folder's remembered state, else `mode`, else the folder's own.
//! The tree is drawn on one thread, so the state sits in a thread-local like the other tree
//! settings.

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::fmt::Debug;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Folds {
    /// Changes whenever the defaults change: part of every folder's id when not 0.
    pub generation: u32,
    /// Expand all (true) or Collapse all (false) was the last bulk change.
    pub mode: Option<bool>,
    /// The state each folder showed last, by its key.
    pub open: BTreeMap<String, bool>,
}

impl Folds {
    /// The state a folder with this key starts from, when it is not the folder's own.
    pub fn initial(&self, key: &str) -> Option<bool> {
        self.open.get(key).copied().or(self.mode)
    }

    /// A folder was drawn, open or closed. True when that is news.
    pub fn seen(&mut self, key: &str, open: bool) -> bool {
        if self.open.get(key) == Some(&open) {
            return false;
        }
        self.open.insert(key.to_string(), open);
        true
    }

    pub fn expand_all(&mut self) {
        self.open.clear();
        self.mode = Some(true);
        self.generation += 1;
    }

    pub fn collapse_all(&mut self) {
        self.open.clear();
        self.mode = Some(false);
        self.generation += 1;
    }

    /// Start from what a case remembered (empty: every folder as it is drawn first).
    pub fn restore(&mut self, open: BTreeMap<String, bool>, mode: Option<bool>) {
        self.open = open;
        self.mode = mode;
        self.generation += 1;
    }
}

thread_local! {
    static FOLDS: RefCell<Folds> = RefCell::new(Folds::default());
}

/// The key of a folder drawn under `salt` (the same text on both sides of a store).
pub fn key(salt: &impl Debug) -> String {
    format!("{salt:?}")
}

pub fn with<R>(f: impl FnOnce(&mut Folds) -> R) -> R {
    FOLDS.with(|c| f(&mut c.borrow_mut()))
}

/// A folder under `salt` was drawn, open or closed.
pub fn seen(salt: &impl Debug, open: bool) {
    let k = key(salt);
    with(|f| f.seen(&k, open));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expand_and_collapse_change_the_start_and_the_ids() {
        let mut f = Folds::default();
        f.seen("a", false);
        f.expand_all();
        assert_eq!((f.generation, f.mode, f.initial("a")), (1, Some(true), Some(true)));
        f.seen("a", false);
        assert_eq!(f.initial("a"), Some(false));
        f.collapse_all();
        assert_eq!((f.generation, f.initial("a"), f.initial("b")), (2, Some(false), Some(false)));
    }

    #[test]
    fn nothing_remembered_leaves_the_folders_own_default() {
        let f = Folds::default();
        assert_eq!(f.initial("x"), None);
    }

    #[test]
    fn restore_gives_the_case_its_folders() {
        let mut f = Folds::default();
        f.expand_all();
        let mut m = BTreeMap::new();
        m.insert("\"regions\"".to_string(), false);
        f.restore(m, None);
        assert_eq!(f.generation, 2);
        assert_eq!(f.initial("\"regions\""), Some(false));
        assert_eq!(f.initial("\"plots\""), None);
    }

    #[test]
    fn seen_says_whether_it_is_news() {
        let mut f = Folds::default();
        assert!(f.seen("a", true));
        assert!(!f.seen("a", true));
        assert!(f.seen("a", false));
    }

    #[test]
    fn key_is_stable_for_str_and_string() {
        assert_eq!(key(&"regions"), key(&"regions".to_string()));
    }
}
