// SPDX-License-Identifier: AGPL-3.0-or-later
//! The dialogs that hold the keyboard and the mouse until they are answered.

use eframe::egui;

/// A modal dialog named `name`. Its list boxes and menus open above it: the dialog sits in the
/// layer of the windows, below the popups, where egui's own modal sits among them and hides the
/// list a drop-down opens (the Units list in the New case dialog showed only its last line).
pub fn new(name: &str) -> egui::Modal {
    let id = egui::Id::unique(name);
    egui::Modal::new(id).area(egui::Modal::default_area(id).order(egui::Order::Middle))
}
