// SPDX-License-Identifier: AGPL-3.0-or-later
//! Selection history: Back and Forward through the last 50 selections (Alt+Left / Alt+Right, the
//! mouse's back and forward buttons, the arrows on the toolbar). View state only. Plain logic,
//! no GUI: Studio tells it the selection once a frame and asks for the step to go to.

/// How many selections are kept.
pub const MAX: usize = 50;

#[derive(Clone, Debug)]
pub struct History<T> {
    items: Vec<T>,
    /// The entry that is the selection now.
    at: usize,
}

impl<T> Default for History<T> {
    fn default() -> Self {
        History { items: vec![], at: 0 }
    }
}

impl<T: Clone + PartialEq> History<T> {
    /// The selection is `t` now. A new one becomes the latest step (what could have been gone
    /// forward to is dropped); the same one again, or the one Back or Forward just went to,
    /// changes nothing.
    pub fn observe(&mut self, t: &T) {
        if self.items.get(self.at) == Some(t) {
            return;
        }
        self.items.truncate((self.at + 1).min(self.items.len()));
        self.items.push(t.clone());
        if self.items.len() > MAX {
            self.items.remove(0);
        }
        self.at = self.items.len() - 1;
    }

    fn find_back(&self, ok: &impl Fn(&T) -> bool) -> Option<usize> {
        (0..self.at.min(self.items.len())).rev().find(|&i| ok(&self.items[i]))
    }

    fn find_forward(&self, ok: &impl Fn(&T) -> bool) -> Option<usize> {
        (self.at + 1..self.items.len()).find(|&i| ok(&self.items[i]))
    }

    /// Whether Back has somewhere to go: an earlier selection that `ok` accepts (it still exists).
    pub fn can_back(&self, ok: impl Fn(&T) -> bool) -> bool {
        self.find_back(&ok).is_some()
    }

    pub fn can_forward(&self, ok: impl Fn(&T) -> bool) -> bool {
        self.find_forward(&ok).is_some()
    }

    /// Go back to the previous selection that `ok` accepts.
    pub fn back(&mut self, ok: impl Fn(&T) -> bool) -> Option<T> {
        let i = self.find_back(&ok)?;
        self.at = i;
        Some(self.items[i].clone())
    }

    pub fn forward(&mut self, ok: impl Fn(&T) -> bool) -> Option<T> {
        let i = self.find_forward(&ok)?;
        self.at = i;
        Some(self.items[i].clone())
    }

    pub fn clear(&mut self) {
        self.items.clear();
        self.at = 0;
    }

    #[cfg(test)]
    pub fn len(&self) -> usize {
        self.items.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all(_: &i32) -> bool {
        true
    }

    #[test]
    fn back_and_forward_walk_the_steps() {
        let mut h = History::default();
        for n in [1, 2, 3] {
            h.observe(&n);
        }
        assert_eq!(h.back(all), Some(2));
        // the selection Studio now reports is the one gone to: no new step
        h.observe(&2);
        assert_eq!(h.back(all), Some(1));
        assert_eq!(h.back(all), None);
        assert_eq!(h.forward(all), Some(2));
        assert_eq!(h.forward(all), Some(3));
        assert_eq!(h.forward(all), None);
    }

    #[test]
    fn a_new_selection_drops_forward() {
        let mut h = History::default();
        for n in [1, 2, 3] {
            h.observe(&n);
        }
        h.back(all);
        h.observe(&9);
        assert!(!h.can_forward(all));
        assert_eq!(h.back(all), Some(2));
    }

    #[test]
    fn same_selection_twice_is_one_step() {
        let mut h = History::default();
        h.observe(&1);
        h.observe(&1);
        assert_eq!(h.len(), 1);
    }

    #[test]
    fn keeps_the_last_fifty() {
        let mut h = History::default();
        for n in 0..80 {
            h.observe(&n);
        }
        assert_eq!(h.len(), MAX);
        let mut steps = 0;
        while h.back(all).is_some() {
            steps += 1;
        }
        assert_eq!(steps, MAX - 1);
        assert_eq!(h.back(all), None);
    }

    #[test]
    fn skips_what_is_gone() {
        let mut h = History::default();
        for n in [1, 2, 3, 4] {
            h.observe(&n);
        }
        let alive = |n: &i32| *n != 2 && *n != 3;
        assert!(h.can_back(alive));
        assert_eq!(h.back(alive), Some(1));
        assert!(!h.can_back(alive));
        assert_eq!(h.forward(alive), Some(4));
    }

    #[test]
    fn clear_forgets() {
        let mut h = History::default();
        h.observe(&1);
        h.observe(&2);
        h.clear();
        assert!(!h.can_back(all));
        h.observe(&5);
        assert_eq!(h.len(), 1);
    }
}
