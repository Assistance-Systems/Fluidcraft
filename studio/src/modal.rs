// SPDX-License-Identifier: AGPL-3.0-or-later
//! The dialogs that hold the keyboard and the mouse until they are answered.

use eframe::egui;

/// A modal dialog named `name`. It opens in the middle of the window and keeps its top where that
/// was while it is open, so what you point at stays put when the form below gets a row more or
/// less. Its list boxes and menus open above it: the dialog sits in the layer of the windows, below
/// the popups, where egui's own modal sits among them and hides the list a drop-down opens (the
/// Units list in the New case dialog showed only its last line).
pub fn new(ctx: &egui::Context, name: &str) -> egui::Modal {
    let id = egui::Id::unique(name);
    let area = egui::Modal::default_area(id).order(egui::Order::Middle);
    egui::Modal::new(id).area(match held_top(ctx, id) {
        Some(y) => area.anchor(egui::Align2::CENTER_TOP, egui::vec2(0.0, y - ctx.content_rect().top())),
        None => area,
    })
}

/// How many passes a dialog that opens takes to find its size: egui lays it out once unseen, and
/// texts that wrap come out right in the pass after.
const SETTLES_IN: u64 = 3;

/// A dialog that is open: the pass it opened in, the last one it was drawn in, and where its top is
/// held.
#[derive(Clone, Copy)]
struct Open {
    since: u64,
    drawn: u64,
    top: Option<f32>,
}

/// Where the dialog `id` has its top; `None` while it opens, in the middle of the window.
fn held_top(ctx: &egui::Context, id: egui::Id) -> Option<f32> {
    let (now, key) = (ctx.cumulative_pass_nr(), id.with("keeps its place"));
    let was: Option<Open> = ctx.data(|d| d.get_temp(key));
    let mut open = was.filter(|o| o.drawn + 1 >= now).unwrap_or(Open { since: now, drawn: now, top: None });
    open.drawn = now;
    if open.top.is_none() && now >= open.since + SETTLES_IN {
        open.top = ctx.memory(|m| m.area_rect(id)).map(|r| r.top());
    }
    ctx.data_mut(|d| d.insert_temp(key, open));
    open.top
}

/// Where the work area starts, as the windows see it: the bottom of the menu bar and the ribbon.
const WORK_AREA_TOP: &str = "work area starts at";

/// Tell the windows where the work area starts (the bottom of the menu bar and the ribbon), once a
/// frame, after those are laid out.
pub fn set_work_area_top(ctx: &egui::Context, y: f32) {
    ctx.data_mut(|d| d.insert_temp(egui::Id::unique(WORK_AREA_TOP), y));
}

/// The part of the window the windows may be in: all of it below the menu bar and the ribbon.
pub fn work_area(ctx: &egui::Context) -> egui::Rect {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_dialog_opens_in_the_middle_and_keeps_its_top_while_its_form_changes() {
        let ctx = egui::Context::default();
        let window = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(900.0, 700.0));
        let show = |rows: usize| {
            let mut at = egui::Rect::NOTHING;
            ctx.run_ui(egui::RawInput { screen_rect: Some(window), ..Default::default() }, |ui| {
                let m = new(ui.ctx(), "a form").show(ui.ctx(), |ui| {
                    for _ in 0..rows {
                        ui.label("a row");
                    }
                });
                at = m.response.rect;
            })
            .drop_without_applying_deltas();
            at
        };
        let nothing = || ctx.run_ui(egui::RawInput { screen_rect: Some(window), ..Default::default() }, |_| {}).drop_without_applying_deltas();
        let settled = |rows: usize| {
            for _ in 0..5 {
                show(rows);
            }
            show(rows)
        };

        let opened = settled(6);
        assert!((opened.center() - window.center()).length() < 2.0, "{opened:?}");
        // a row more, and three less: the top stays
        for rows in [7, 4] {
            let now = settled(rows);
            assert_eq!(now.top(), opened.top(), "{rows} rows");
            assert!((now.center().x - window.center().x).abs() < 1.0, "{now:?}");
            assert_ne!(now.height(), opened.height());
        }
        // one that gets too tall for the place under it goes up as far as it has to
        let tall = settled(30);
        assert!(tall.top() < opened.top() && tall.bottom() <= window.bottom() + 0.5, "{tall:?}");
        // closed and opened again, it is in the middle again
        nothing();
        nothing();
        let again = settled(4);
        assert!((again.center() - window.center()).length() < 2.0, "{again:?}");
    }
}
