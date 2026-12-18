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

/// Where the work area starts, as the windows see it: the bottom of the menu bar and the ribbon.
const WORK_AREA_TOP: &str = "work area starts at";

/// Tell the windows where the work area starts (the bottom of the menu bar and the ribbon), once a
/// frame, after those are laid out.
pub fn set_work_area_top(ctx: &egui::Context, y: f32) {
    ctx.data_mut(|d| d.insert_temp(egui::Id::unique(WORK_AREA_TOP), y));
}

/// The part of the window the windows may be in: all of it below the menu bar and the ribbon.
fn work_area(ctx: &egui::Context) -> egui::Rect {
    let mut area = ctx.content_rect();
    let top: f32 = ctx.data(|d| d.get_temp(egui::Id::unique(WORK_AREA_TOP))).unwrap_or(0.0);
    area.min.y = area.min.y.max(top).min(area.max.y);
    area
}

/// A window titled `title`, held to the work area: it opens below the menu bar and the ribbon (egui
/// opens a new window in the top left corner of the whole window, over the menu) and cannot be
/// dragged over them, so the menu is always within reach.
pub fn window<'a>(ctx: &egui::Context, title: impl Into<egui::WidgetText>) -> egui::Window<'a> {
    egui::Window::new(title).constrain_to(work_area(ctx))
}
