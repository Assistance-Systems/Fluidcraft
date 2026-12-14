// SPDX-License-Identifier: AGPL-3.0-or-later
//! The work area's layout: one pane, two side by side, two stacked or four, each pane holding
//! one open tab. View state only (kept per case in Studio's storage, see [`crate::casestate`]),
//! not an undo step and not in the case file. No GUI in here: the panes hold tab keys (tree
//! paths) and the rectangles come from plain maths, so it is all tested without a window.

use serde::{Deserialize, Serialize};

/// How the work area is divided. In the View > Layout menu: Single, Two side by side, Two
/// stacked, Four.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Preset {
    #[default]
    Single,
    /// Two panes next to each other (along X on the screen).
    SideBySide,
    /// Two panes one above the other.
    Stacked,
    /// Two by two.
    Four,
}

impl Preset {
    pub const ALL: [Preset; 4] = [Preset::Single, Preset::SideBySide, Preset::Stacked, Preset::Four];

    pub fn panes(self) -> usize {
        match self {
            Preset::Single => 1,
            Preset::SideBySide | Preset::Stacked => 2,
            Preset::Four => 4,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Preset::Single => "Single",
            Preset::SideBySide => "Two side by side",
            Preset::Stacked => "Two stacked",
            Preset::Four => "Four",
        }
    }
}

/// The tabs' keys: a tab is identified by its tree path.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct Layout {
    pub preset: Preset,
    /// The tab each pane shows (`None`: empty, it says to pick a tab).
    pub panes: Vec<Option<String>>,
    /// The pane that has the focus: a click on a tab in the tab row puts that tab in it.
    pub focus: usize,
    /// Two scenes show the same view: turning one turns the other.
    pub link_cameras: bool,
}

impl Default for Layout {
    fn default() -> Self {
        Layout { preset: Preset::Single, panes: vec![None], focus: 0, link_cameras: false }
    }
}

impl Layout {
    pub fn is_single(&self) -> bool {
        self.preset == Preset::Single
    }

    /// Make `panes` and `focus` fit the preset (after reading stored state).
    pub fn normalize(&mut self) {
        self.panes.resize(self.preset.panes(), None);
        if self.focus >= self.panes.len() {
            self.focus = 0;
        }
    }

    /// The key shown in pane `i`.
    pub fn pane(&self, i: usize) -> Option<&str> {
        self.panes.get(i).and_then(|p| p.as_deref())
    }

    /// The tab of the focused pane.
    pub fn focused(&self) -> Option<&str> {
        self.pane(self.focus)
    }

    /// Whether `key` shows in some pane.
    pub fn shows(&self, key: &str) -> bool {
        self.panes.iter().any(|p| p.as_deref() == Some(key))
    }

    /// Take the active tab: when a pane shows it, that pane has the focus; else the focused pane
    /// shows it. Called every frame with the tab the tab row says is active.
    pub fn sync_active(&mut self, active: Option<&str>) {
        self.normalize();
        let Some(key) = active else {
            self.panes[self.focus] = None;
            return;
        };
        match self.panes.iter().position(|p| p.as_deref() == Some(key)) {
            Some(i) => self.focus = i,
            None => self.panes[self.focus] = Some(key.to_string()),
        }
    }

    /// Divide the area as `preset`. Panes that stay keep their tabs; new panes take the open tabs
    /// that show nowhere yet, in order. The focused pane (and so the active tab) stays.
    pub fn set_preset(&mut self, preset: Preset, tabs: &[String]) {
        self.normalize();
        let active = self.focused().map(str::to_string);
        self.preset = preset;
        let n = preset.panes();
        self.panes.truncate(n);
        self.panes.resize(n, None);
        if self.focus >= n {
            self.focus = 0;
            self.panes[0] = active;
            // the same tab must not show twice
            for i in 1..n {
                if self.panes[i] == self.panes[0] {
                    self.panes[i] = None;
                }
            }
        }
        for i in 0..n {
            if self.panes[i].is_none() {
                let next = tabs.iter().find(|t| !self.shows(t));
                self.panes[i] = next.cloned();
            }
        }
    }

    /// Tab right-click > Show side by side / Show stacked: `key` gets a pane next to (or under)
    /// the focused one. With four panes it takes the next pane.
    pub fn show_beside(&mut self, key: &str, stacked: bool) {
        self.normalize();
        if self.preset == Preset::Single {
            self.preset = if stacked { Preset::Stacked } else { Preset::SideBySide };
            self.panes.resize(2, None);
        } else if self.preset != Preset::Four {
            self.preset = if stacked { Preset::Stacked } else { Preset::SideBySide };
        }
        let n = self.panes.len();
        // the tab already shows in some pane: just give it the focus
        if let Some(i) = self.panes.iter().position(|p| p.as_deref() == Some(key)) {
            if i != self.focus {
                self.focus = i;
                return;
            }
        }
        // the tab being shown beside itself is no use: the other pane waits for the next pick
        if self.pane(self.focus) == Some(key) {
            return;
        }
        let other = (self.focus + 1) % n;
        self.panes[other] = Some(key.to_string());
    }

    /// A tab was closed (or no longer exists): its pane is empty.
    #[cfg(test)]
    pub fn forget(&mut self, key: &str) {
        for p in self.panes.iter_mut() {
            if p.as_deref() == Some(key) {
                *p = None;
            }
        }
    }

    /// Keep only panes whose tab is among `tabs`.
    pub fn retain(&mut self, tabs: &[String]) {
        for p in self.panes.iter_mut() {
            if p.as_ref().is_some_and(|k| !tabs.contains(k)) {
                *p = None;
            }
        }
    }

    /// View > Reset layout: one pane showing the active tab, cameras unlinked.
    pub fn reset(&mut self, active: Option<&str>) {
        *self = Layout::default();
        self.panes[0] = active.map(str::to_string);
    }

    /// The panes' rectangles (x, y, width, height) in `area`, with `gap` between them.
    pub fn rects(&self, area: [f32; 4], gap: f32) -> Vec<[f32; 4]> {
        let [x, y, w, h] = area;
        let half = |len: f32| ((len - gap) / 2.0).max(0.0);
        match self.preset {
            Preset::Single => vec![area],
            Preset::SideBySide => {
                let hw = half(w);
                vec![[x, y, hw, h], [x + hw + gap, y, hw, h]]
            }
            Preset::Stacked => {
                let hh = half(h);
                vec![[x, y, w, hh], [x, y + hh + gap, w, hh]]
            }
            Preset::Four => {
                let (hw, hh) = (half(w), half(h));
                vec![[x, y, hw, hh], [x + hw + gap, y, hw, hh], [x, y + hh + gap, hw, hh], [x + hw + gap, y + hh + gap, hw, hh]]
            }
        }
    }
}

/// How a 3D view is turned, as far as two linked scenes share it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pose {
    pub yaw: f32,
    pub pitch: f32,
    pub roll: f32,
    pub zoom: f32,
    pub pan: [f32; 2],
}

/// Which of two linked views to set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    First,
    Second,
}

/// Link cameras: remembers the pose both views had, and says which view to set to which pose
/// when one of them was moved. The first one moved wins when both change in a frame.
#[derive(Clone, Debug, Default)]
pub struct LinkSync {
    last: Option<Pose>,
}

impl LinkSync {
    pub fn step(&mut self, a: Pose, b: Pose) -> Option<(Side, Pose)> {
        match self.last {
            None => {
                self.last = Some(a);
                (a != b).then_some((Side::Second, a))
            }
            Some(l) if a != l => {
                self.last = Some(a);
                (a != b).then_some((Side::Second, a))
            }
            Some(l) if b != l => {
                self.last = Some(b);
                Some((Side::First, b))
            }
            _ => None,
        }
    }

    /// Forget the pose (links were turned off or the panes changed).
    pub fn reset(&mut self) {
        self.last = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tabs(n: usize) -> Vec<String> {
        (0..n).map(|i| format!("scenes/S{i}")).collect()
    }

    #[test]
    fn default_is_single() {
        let l = Layout::default();
        assert!(l.is_single());
        assert_eq!(l.panes.len(), 1);
    }

    #[test]
    fn sync_active_puts_tab_in_focused_pane_or_moves_focus() {
        let t = tabs(3);
        let mut l = Layout::default();
        l.sync_active(Some(&t[0]));
        assert_eq!(l.focused(), Some(t[0].as_str()));
        l.set_preset(Preset::SideBySide, &t);
        assert_eq!(l.panes, vec![Some(t[0].clone()), Some(t[1].clone())]);
        // an active tab that shows in pane 1 moves the focus there
        l.sync_active(Some(&t[1]));
        assert_eq!(l.focus, 1);
        // a tab that shows nowhere replaces the focused pane's
        l.sync_active(Some(&t[2]));
        assert_eq!(l.panes, vec![Some(t[0].clone()), Some(t[2].clone())]);
    }

    #[test]
    fn four_then_single_keeps_focused_tab() {
        let t = tabs(5);
        let mut l = Layout::default();
        l.sync_active(Some(&t[0]));
        l.set_preset(Preset::Four, &t);
        assert_eq!(l.panes.iter().flatten().count(), 4);
        l.focus = 2;
        let kept = l.panes[2].clone();
        l.set_preset(Preset::Single, &t);
        assert_eq!(l.panes, vec![kept]);
        assert_eq!(l.focus, 0);
    }

    #[test]
    fn show_beside_and_stacked() {
        let t = tabs(3);
        let mut l = Layout::default();
        l.sync_active(Some(&t[0]));
        l.show_beside(&t[2], false);
        assert_eq!(l.preset, Preset::SideBySide);
        assert_eq!(l.panes, vec![Some(t[0].clone()), Some(t[2].clone())]);
        l.show_beside(&t[1], true);
        assert_eq!(l.preset, Preset::Stacked);
        assert_eq!(l.panes, vec![Some(t[0].clone()), Some(t[1].clone())]);
    }

    #[test]
    fn show_beside_itself_leaves_other_pane_empty() {
        let t = tabs(2);
        let mut l = Layout::default();
        l.sync_active(Some(&t[0]));
        l.show_beside(&t[0], false);
        assert_eq!(l.panes, vec![Some(t[0].clone()), None]);
    }

    #[test]
    fn forget_and_retain_empty_panes() {
        let t = tabs(2);
        let mut l = Layout::default();
        l.sync_active(Some(&t[0]));
        l.set_preset(Preset::Stacked, &t);
        l.forget(&t[1]);
        assert_eq!(l.panes[1], None);
        l.set_preset(Preset::Stacked, &t);
        l.retain(&t[..1]);
        assert_eq!(l.panes, vec![Some(t[0].clone()), None]);
    }

    #[test]
    fn reset_goes_to_one_pane() {
        let t = tabs(2);
        let mut l = Layout::default();
        l.set_preset(Preset::Four, &t);
        l.link_cameras = true;
        l.reset(Some(&t[1]));
        assert!(l.is_single() && !l.link_cameras);
        assert_eq!(l.panes, vec![Some(t[1].clone())]);
    }

    #[test]
    fn rects_tile_the_area() {
        let mut l = Layout::default();
        let area = [10.0, 20.0, 104.0, 54.0];
        assert_eq!(l.rects(area, 4.0), vec![area]);
        l.preset = Preset::SideBySide;
        assert_eq!(l.rects(area, 4.0), vec![[10.0, 20.0, 50.0, 54.0], [64.0, 20.0, 50.0, 54.0]]);
        l.preset = Preset::Stacked;
        assert_eq!(l.rects(area, 4.0), vec![[10.0, 20.0, 104.0, 25.0], [10.0, 49.0, 104.0, 25.0]]);
        l.preset = Preset::Four;
        assert_eq!(l.rects(area, 4.0).len(), 4);
    }

    #[test]
    fn json_round_trip_and_old_state() {
        let t = tabs(2);
        let mut l = Layout::default();
        l.sync_active(Some(&t[0]));
        l.set_preset(Preset::SideBySide, &t);
        l.link_cameras = true;
        let s = serde_json::to_string(&l).unwrap();
        assert_eq!(serde_json::from_str::<Layout>(&s).unwrap(), l);
        // missing or short fields read as the default, then fit the preset
        let mut p: Layout = serde_json::from_str(r#"{"preset":"Four"}"#).unwrap();
        p.normalize();
        assert_eq!(p.panes.len(), 4);
    }

    fn pose(yaw: f32) -> Pose {
        Pose { yaw, pitch: 0.0, roll: 0.0, zoom: 1.0, pan: [0.0; 2] }
    }

    #[test]
    fn link_follows_the_one_that_moved() {
        let mut s = LinkSync::default();
        // starting: the second takes the first's pose
        assert_eq!(s.step(pose(0.0), pose(1.0)), Some((Side::Second, pose(0.0))));
        assert_eq!(s.step(pose(0.0), pose(0.0)), None);
        // the user turns the second
        assert_eq!(s.step(pose(0.0), pose(0.5)), Some((Side::First, pose(0.5))));
        assert_eq!(s.step(pose(0.5), pose(0.5)), None);
        // the user turns the first
        assert_eq!(s.step(pose(0.7), pose(0.5)), Some((Side::Second, pose(0.7))));
    }
}
