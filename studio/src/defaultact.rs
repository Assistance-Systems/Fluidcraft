// SPDX-License-Identifier: AGPL-3.0-or-later
//! Double-click and Enter on a node do its default action ([`crate::nodeactions`], the first entry
//! of its menu): a view opens, an object takes you to its first property field, and a node that
//! has no field to type in explains itself (its glossary entry). The properties panel cannot be
//! asked for "the first field" by name, so the request waits in egui's memory and the first number
//! field drawn takes it ([`offer`]); when none does within a few frames the node's glossary entry
//! opens instead ([`Wait`]).

use eframe::egui;

fn id() -> egui::Id {
    egui::Id::unique("fluidcraft_focus_first_field")
}

/// Ask for the keyboard to go to the first property field drawn from now on.
pub fn ask(ctx: &egui::Context) {
    ctx.data_mut(|d| d.insert_temp(id(), true));
    ctx.request_repaint();
}

/// Whether a request is waiting for a field.
pub fn pending(ctx: &egui::Context) -> bool {
    ctx.data(|d| d.get_temp::<bool>(id())).unwrap_or(false)
}

/// Drop a waiting request.
pub fn clear(ctx: &egui::Context) {
    ctx.data_mut(|d| d.remove::<bool>(id()));
}

/// A property field was drawn as `r`: it takes a waiting request (the first one drawn wins).
pub fn offer(ui: &egui::Ui, r: &egui::Response) {
    if ui.is_enabled() && pending(&r.ctx) {
        r.request_focus();
        clear(&r.ctx);
    }
}

/// How many frames a request waits for a field before the node explains itself.
pub const FRAMES: u64 = 3;

/// A request made at some frame, watched until a field takes it or it times out.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Wait {
    pub since: u64,
}

/// What to do about a wait at frame `now`: `Some(true)` the request timed out (explain the
/// node), `Some(false)` a field took it, `None` keep waiting.
pub fn check(w: Wait, now: u64, still_pending: bool) -> Option<bool> {
    if !still_pending {
        Some(false)
    } else if now >= w.since + FRAMES {
        Some(true)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_first_field_drawn_takes_the_request() {
        let ctx = egui::Context::default();
        let mut taken = vec![];
        ask(&ctx);
        let out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let mut a = String::new();
            let mut b = String::new();
            for (i, s) in [&mut a, &mut b].into_iter().enumerate() {
                let r = ui.add(egui::TextEdit::singleline(s));
                let was = pending(&r.ctx);
                offer(ui, &r);
                taken.push((i, was, pending(&r.ctx)));
            }
        });
        out.drop_without_applying_deltas();
        assert_eq!(taken, vec![(0, true, false), (1, false, false)], "only the first field takes it");
    }

    /// Double-click and Enter do the first entry of a node's menu: every node of the tree has one.
    #[test]
    fn every_node_of_the_tree_has_a_default_action() {
        use crate::nodeactions::{actions, find, Role, State};
        let case = fluidcraft::case::Case::default();
        let nodes = crate::treefilter::tree_nodes(&case, true);
        assert!(nodes.len() > 10);
        for f in nodes {
            let list = actions(&case, &f.node, State::default());
            // (a node `nodeactions::resolve` does not know yet, such as a newer physics model, has no menu at all)
            if list.is_empty() {
                continue;
            }
            let d = find(&list, Role::Default).unwrap_or_else(|| panic!("{} has no default action", f.node.path()));
            assert!(matches!(d.studio, Some("edit" | "open")), "{}: {:?}", f.node.path(), d.studio);
            // a view opens, an object is edited
            assert_eq!(d.studio == Some("open"), f.node.is_view(), "{}", f.node.path());
        }
    }

    #[test]
    fn a_request_with_no_field_times_out_into_the_glossary() {
        let w = Wait { since: 10 };
        assert_eq!(check(w, 10, true), None);
        assert_eq!(check(w, 12, true), None);
        assert_eq!(check(w, 13, true), Some(true));
        assert_eq!(check(w, 11, false), Some(false), "a field took it");
    }
}
