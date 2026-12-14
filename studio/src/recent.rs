// SPDX-License-Identifier: AGPL-3.0-or-later
//! Recent cases: the last ten case files opened or saved, newest first, kept between sessions
//! in Studio's storage. A file that has been moved or deleted stays in the list, greyed, until
//! the user removes it, so a case on a disconnected drive is not forgotten.

use std::path::{Path, PathBuf};

/// The key the list is stored under.
pub const KEY: &str = "recent_cases";
/// The key the pinned cases are stored under.
pub const PINNED_KEY: &str = "recent_pinned";
/// How many cases the list keeps.
pub const MAX: usize = 10;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct RecentCases {
    paths: Vec<PathBuf>,
    /// Cases kept on top of the list; they do not count against [`MAX`] and do not drop off.
    pinned: Vec<PathBuf>,
}

/// One row of the list: the case, whether its file is there, whether it is pinned, and when the
/// file was last saved (None when it is not there).
#[derive(Clone, Debug, PartialEq)]
pub struct Entry {
    pub path: PathBuf,
    pub there: bool,
    pub pinned: bool,
    pub saved: Option<std::time::SystemTime>,
}

impl Entry {
    /// The hover text: the full path and when the file was last saved.
    pub fn hover(&self) -> String {
        match self.saved.and_then(|t| t.elapsed().ok()) {
            Some(ago) => format!("{}\nlast saved {}", self.path.display(), ago_text(ago.as_secs())),
            None if !self.there => format!("{}\nnot found: moved or deleted, or its drive is not connected", self.path.display()),
            None => self.path.display().to_string(),
        }
    }
}

/// "3 minutes ago", "2 days ago".
pub fn ago_text(s: u64) -> String {
    let (n, unit) = match s {
        0..=59 => return "just now".into(),
        60..=3599 => (s / 60, "minute"),
        3600..=86399 => (s / 3600, "hour"),
        _ => (s / 86400, "day"),
    };
    format!("{n} {unit}{} ago", if n == 1 { "" } else { "s" })
}

impl RecentCases {
    /// The list from its stored text (a JSON list of paths); anything unreadable gives an
    /// empty list.
    pub fn from_json(text: &str) -> RecentCases {
        let stored: Vec<PathBuf> = serde_json::from_str(text).unwrap_or_default();
        let mut r = RecentCases::default();
        for p in stored.iter().rev() {
            r.push(p);
        }
        r
    }

    pub fn to_json(&self) -> String {
        serde_json::to_string(&self.paths).unwrap_or_else(|_| "[]".into())
    }

    /// Put `p` first, moving it up when it is in the list already; the oldest beyond [`MAX`]
    /// drop off.
    pub fn push(&mut self, p: &Path) {
        let p = std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf());
        if self.is_pinned(&p) {
            return;
        }
        self.paths.retain(|q| *q != p);
        self.paths.insert(0, p);
        self.paths.truncate(MAX);
    }

    pub fn remove(&mut self, p: &Path) {
        self.paths.retain(|q| q != p);
        self.pinned.retain(|q| q != p);
    }

    pub fn is_pinned(&self, p: &Path) -> bool {
        self.pinned.iter().any(|q| q == p)
    }

    /// Pin `p` (kept on top, never dropped) or unpin it (it goes back among the recent ones).
    pub fn set_pinned(&mut self, p: &Path, pin: bool) {
        let p = std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf());
        self.pinned.retain(|q| *q != p);
        if pin {
            self.pinned.push(p.clone());
            self.paths.retain(|q| *q != p);
        } else {
            self.paths.insert(0, p);
            self.paths.truncate(MAX);
        }
    }

    pub fn is_empty(&self) -> bool {
        self.paths.is_empty() && self.pinned.is_empty()
    }

    /// Every case: the pinned ones first (in the order they were pinned), then the others,
    /// newest first.
    pub fn entries(&self) -> Vec<Entry> {
        let one = |p: &PathBuf, pinned| {
            let meta = std::fs::metadata(p).ok().filter(|m| m.is_file());
            Entry { path: p.clone(), there: meta.is_some(), pinned, saved: meta.and_then(|m| m.modified().ok()) }
        };
        self.pinned.iter().map(|p| one(p, true)).chain(self.paths.iter().map(|p| one(p, false))).collect()
    }

    /// The list Studio kept last time (empty without storage).
    pub fn load(storage: Option<&dyn eframe::Storage>) -> RecentCases {
        let mut r = storage.and_then(|s| s.get_string(KEY)).map(|t| RecentCases::from_json(&t)).unwrap_or_default();
        r.pinned = storage.and_then(|s| s.get_string(PINNED_KEY)).and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_default();
        r
    }

    pub fn store(&self, storage: &mut dyn eframe::Storage) {
        storage.set_string(KEY, self.to_json());
        storage.set_string(PINNED_KEY, serde_json::to_string(&self.pinned).unwrap_or_else(|_| "[]".into()));
    }
}

/// The file name to show for a case, and the folder it is in.
pub fn split(p: &Path) -> (String, String) {
    let name = p.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| p.display().to_string());
    let dir = p.parent().map(|d| d.display().to_string()).unwrap_or_default();
    (name, dir)
}

/// The file name a save dialog offers: the case's own for Save as, "… copy" for Save a copy, and
/// case.fluidcraft.toml for a case not saved yet.
pub fn save_name(own: Option<&Path>, copy: bool) -> String {
    let stem = own.and_then(|p| p.file_name()).map(|f| {
        let f = f.to_string_lossy();
        f.strip_suffix(".fluidcraft.toml").or_else(|| f.strip_suffix(".toml")).unwrap_or(&f).to_string()
    });
    match stem.filter(|s| !s.is_empty()) {
        Some(s) if copy => format!("{s} copy.fluidcraft.toml"),
        Some(s) => format!("{s}.fluidcraft.toml"),
        None => "case.fluidcraft.toml".into(),
    }
}

/// The window's title: the case's file and the folder it is in (the whole path shows where the
/// title is shown in full, as in the taskbar), with a star while changes are unsaved.
pub fn window_title(case: Option<&Path>, dirty: bool) -> String {
    let star = if dirty { "* " } else { "" };
    match case {
        Some(p) => {
            let (name, dir) = split(p);
            if dir.is_empty() {
                format!("{star}{name} - FluidCraft Studio")
            } else {
                format!("{star}{name} ({dir}) - FluidCraft Studio")
            }
        }
        None => format!("{star}new case - FluidCraft Studio"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn newest_first_without_repeats_and_at_most_ten() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-recent-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = |i: usize| dir.join(format!("case{i}.fluidcraft.toml"));
        let mut r = RecentCases::default();
        assert!(r.is_empty());
        for i in 0..12 {
            std::fs::write(file(i), "").unwrap();
            r.push(&file(i));
        }
        let e = r.entries();
        assert_eq!(e.len(), MAX, "the oldest drop off");
        assert_eq!(e[0].path, file(11), "newest first");
        assert!(e.iter().all(|e| e.there && e.saved.is_some()));
        // opening one again moves it to the top instead of adding it twice
        r.push(&file(5));
        assert_eq!(r.entries()[0].path, file(5));
        assert_eq!(r.entries().iter().filter(|e| e.path == file(5)).count(), 1);
        assert_eq!(r.entries().len(), MAX);
        // a file that is gone stays, marked missing, until removed
        std::fs::remove_file(file(11)).unwrap();
        let gone = r.entries().into_iter().find(|e| e.path == file(11)).unwrap();
        assert!(!gone.there && gone.saved.is_none());
        r.remove(&file(11));
        assert!(r.entries().iter().all(|e| e.path != file(11)));
        // kept as JSON between sessions
        let back = RecentCases::from_json(&r.to_json());
        assert_eq!(back, r);
        assert!(RecentCases::from_json("not json").is_empty());
        // relative paths are kept absolute, so the list works from any folder
        let mut rel = RecentCases::default();
        rel.push(Path::new("some/case.fluidcraft.toml"));
        assert!(rel.entries()[0].path.is_absolute());
        assert_eq!(split(&file(3)).0, "case3.fluidcraft.toml");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn pinned_cases_stay_on_top_and_do_not_drop_off() {
        let file = |i: usize| std::env::temp_dir().join(format!("fluidcraft-pin-{i}.fluidcraft.toml"));
        let mut r = RecentCases::default();
        r.push(&file(0));
        r.set_pinned(&file(0), true);
        for i in 1..=15 {
            r.push(&file(i));
        }
        let e = r.entries();
        assert_eq!(e.len(), MAX + 1, "the pinned case is extra");
        assert!(e[0].pinned && e[0].path == file(0), "pinned on top although the oldest");
        assert!(!e[1].pinned && e[1].path == file(15));
        // opening a pinned case does not add it twice
        r.push(&file(0));
        assert_eq!(r.entries().iter().filter(|e| e.path == file(0)).count(), 1);
        // unpinning puts it among the recent ones, first
        r.set_pinned(&file(0), false);
        assert!(!r.is_pinned(&file(0)));
        assert_eq!(r.entries()[0].path, file(0));
        assert!(!r.entries()[0].pinned);
        // forgetting removes a pin too
        r.set_pinned(&file(3), true);
        r.remove(&file(3));
        assert!(!r.is_pinned(&file(3)) && r.entries().iter().all(|e| e.path != file(3)));
    }

    #[test]
    fn hover_has_the_full_path_and_the_age() {
        let e = Entry { path: "/a/b/c.fluidcraft.toml".into(), there: true, pinned: false, saved: Some(std::time::SystemTime::now() - std::time::Duration::from_secs(7300)) };
        assert_eq!(e.hover(), "/a/b/c.fluidcraft.toml\nlast saved 2 hours ago");
        let gone = Entry { saved: None, there: false, ..e };
        assert!(gone.hover().contains("not found"));
        assert_eq!(ago_text(30), "just now");
        assert_eq!(ago_text(60), "1 minute ago");
        assert_eq!(ago_text(3 * 86400), "3 days ago");
    }

    #[test]
    fn save_dialogs_offer_a_name_and_the_title_has_the_folder() {
        let own = Path::new("cases").join("wing.fluidcraft.toml");
        assert_eq!(save_name(Some(&own), false), "wing.fluidcraft.toml");
        assert_eq!(save_name(Some(&own), true), "wing copy.fluidcraft.toml");
        assert_eq!(save_name(Some(Path::new("old.toml")), true), "old copy.fluidcraft.toml");
        assert_eq!(save_name(None, true), "case.fluidcraft.toml");
        let t = window_title(Some(&own), true);
        assert!(t.starts_with("* wing.fluidcraft.toml (cases)"), "{t}");
        assert_eq!(window_title(None, false), "new case - FluidCraft Studio");
    }
}
