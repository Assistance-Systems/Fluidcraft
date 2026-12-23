// SPDX-License-Identifier: AGPL-3.0-or-later
//! "More settings": the rarely used fields of a panel sit behind a disclosure, so the everyday
//! ones read at a glance. A field you have set yourself always stays visible. The open state is
//! remembered per panel ([`crate::prefs::Prefs::more_open`]), and the command palette still finds
//! a hidden field and opens its disclosure.

use eframe::egui::{self, RichText};

/// A field that sits behind a panel's "More settings".
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hidden {
    /// The panel it is in, which also keys its open state.
    pub panel: &'static str,
    /// The field's name as the panel shows it.
    pub label: &'static str,
    /// Where the panel is, for the palette's detail line.
    pub where_: &'static str,
}

/// Every hidden field of every panel, for the palette.
pub fn hidden() -> Vec<Hidden> {
    crate::automesh::ADVANCED.iter().map(|(_, label)| Hidden { panel: crate::automesh::PANEL, label, where_: "More settings of an automated mesh" }).collect()
}

/// The row that opens and closes the disclosure of `hidden` fields in a grid; `open` is flipped
/// when it is clicked. With nothing hidden it draws nothing.
pub fn row(ui: &mut egui::Ui, open: &mut bool, hidden: usize) {
    if hidden == 0 {
        return;
    }
    crate::app::field(ui, "More settings");
    let text = if *open { "Show fewer".to_string() } else { format!("Show {hidden} more") };
    crate::app::in_row(ui, |ui| {
        if ui.small_button(text).on_hover_text("Rarely used fields; one you have set yourself stays shown. Ctrl+K finds any of them").clicked() {
            *open = !*open;
        }
        if !*open {
            ui.label(RichText::new(format!("{hidden} hidden")).weak().small());
        }
    });
    ui.end_row();
}

/// Which of the fields a panel lists as advanced are shown: all when `open`, else only those
/// `keep` says you have set yourself. Returns (shown, how many stay hidden).
pub fn split<T: Copy>(advanced: &[T], open: bool, keep: impl Fn(&T) -> bool) -> (Vec<T>, usize) {
    let shown: Vec<T> = advanced.iter().copied().filter(|a| open || keep(a)).collect();
    let hidden = advanced.len() - shown.len();
    (shown, hidden)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_closed_disclosure_hides_all_but_what_you_set() {
        let f = [("a", false), ("b", true), ("c", false)];
        let (shown, hidden) = split(&f, false, |x| x.1);
        assert_eq!(shown, vec![("b", true)]);
        assert_eq!(hidden, 2);
        let (shown, hidden) = split(&f, true, |x| x.1);
        assert_eq!((shown.len(), hidden), (3, 0));
    }

    #[test]
    fn every_hidden_field_is_one_the_panel_lists() {
        let h = hidden();
        assert_eq!(h.len(), crate::automesh::ADVANCED.len());
        assert!(h.iter().any(|x| x.label == "Growth rate" && x.panel == crate::automesh::PANEL));
    }
}
