// SPDX-License-Identifier: AGPL-3.0-or-later
//! Studio surfaces. A saved theme takes priority over the light start-up theme.

use eframe::egui::{self, Color32, CornerRadius, Stroke};

/// The theme the user picked. A preference of Studio, not of the case.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Choice {
    /// Follow the computer's light or dark setting.
    System,
    #[default]
    Light,
    Dark,
}

impl Choice {
    pub const ALL: [Choice; 3] = [Choice::System, Choice::Light, Choice::Dark];

    pub fn label(self) -> &'static str {
        match self {
            Choice::System => "As the computer",
            Choice::Light => "Light",
            Choice::Dark => "Dark",
        }
    }

    pub fn key(self) -> &'static str {
        match self {
            Choice::System => "system",
            Choice::Light => "light",
            Choice::Dark => "dark",
        }
    }

    pub fn from_key(k: &str) -> Option<Choice> {
        Choice::ALL.into_iter().find(|c| c.key() == k)
    }
}

/// Give `ctx` Studio's two looks and show the one `choice` asks for.
pub fn apply(ctx: &egui::Context, choice: Choice) {
    ctx.set_visuals_of(egui::Theme::Light, light());
    ctx.set_visuals_of(egui::Theme::Dark, dark());
    ctx.set_theme(match choice {
        Choice::System => egui::ThemePreference::System,
        Choice::Light => egui::ThemePreference::Light,
        Choice::Dark => egui::ThemePreference::Dark,
    });
}

/// The top bar stays dark while the rest of the workspace follows the user's choice.
pub const HEADER: Color32 = Color32::from_rgb(51, 56, 65);
pub const PRIMARY: Color32 = Color32::from_rgb(25, 103, 199);

pub fn accent(v: &egui::Visuals) -> Color32 {
    if v.dark_mode {
        v.hyperlink_color
    } else {
        PRIMARY
    }
}

pub fn header(ui: &mut egui::Ui) {
    let v = ui.visuals_mut();
    *v = dark();
    v.panel_fill = HEADER;
    v.widgets.hovered.weak_bg_fill = Color32::from_rgb(72, 82, 99);
    v.widgets.open.weak_bg_fill = v.widgets.hovered.weak_bg_fill;
    v.widgets.noninteractive.bg_stroke.color = Color32::from_rgb(87, 95, 109);
    ui.spacing_mut().item_spacing.x = 4.0;
}

/// The ground behind the 3D views: a little lighter at the top.
pub fn paint_ground(p: &egui::Painter, rect: egui::Rect, v: &egui::Visuals) {
    let (top, bottom) =
        if v.dark_mode { (Color32::from_rgb(44, 51, 66), Color32::from_rgb(24, 27, 34)) } else { (Color32::from_rgb(239, 243, 248), Color32::from_rgb(203, 211, 222)) };
    let mut m = egui::Mesh::default();
    for (at, colour) in [(rect.left_top(), top), (rect.right_top(), top), (rect.right_bottom(), bottom), (rect.left_bottom(), bottom)] {
        m.colored_vertex(at, colour);
    }
    m.add_triangle(0, 1, 2);
    m.add_triangle(0, 2, 3);
    p.add(egui::Shape::mesh(m));
}

const ACCENT: Color32 = Color32::from_rgb(52, 120, 224);

fn rounded(v: &mut egui::Visuals) {
    let w = &mut v.widgets;
    for s in [&mut w.noninteractive, &mut w.inactive, &mut w.hovered, &mut w.active, &mut w.open] {
        s.corner_radius = CornerRadius::same(3);
    }
    v.window_corner_radius = CornerRadius::same(8);
    v.menu_corner_radius = CornerRadius::same(6);
}

fn light() -> egui::Visuals {
    let mut v = egui::Visuals::light();
    let line = Stroke::new(1.0, Color32::from_rgb(204, 212, 224));
    let text = Color32::from_rgb(38, 46, 59);
    v.panel_fill = Color32::from_rgb(248, 250, 252);
    v.window_fill = Color32::WHITE;
    v.window_stroke = line;
    v.faint_bg_color = Color32::from_rgb(241, 244, 249);
    v.extreme_bg_color = Color32::WHITE;
    v.code_bg_color = v.faint_bg_color;
    v.hyperlink_color = PRIMARY;
    v.selection.bg_fill = Color32::from_rgb(208, 227, 253);
    v.selection.stroke = Stroke::new(1.0, Color32::from_rgb(14, 72, 147));
    v.widgets.noninteractive.bg_stroke = line;
    v.widgets.noninteractive.fg_stroke.color = text;
    v.widgets.inactive.fg_stroke.color = text;
    v.widgets.inactive.weak_bg_fill = Color32::from_rgb(233, 238, 245);
    v.widgets.inactive.bg_fill = Color32::from_rgb(221, 228, 239);
    // a field to type in is white on white: its edge is what shows that it is one
    v.widgets.inactive.bg_stroke = Stroke::new(1.0, Color32::from_rgb(186, 197, 212));
    v.widgets.hovered.weak_bg_fill = Color32::from_rgb(220, 234, 252);
    v.widgets.hovered.bg_fill = v.widgets.hovered.weak_bg_fill;
    v.widgets.hovered.bg_stroke = Stroke::new(1.0, PRIMARY);
    v.widgets.open.weak_bg_fill = v.selection.bg_fill;
    v.widgets.active.weak_bg_fill = v.selection.bg_fill;
    v.widgets.active.bg_fill = v.selection.bg_fill;
    rounded(&mut v);
    v
}

/// Blue-grey panels, a deeper well for the views and text fields, one blue accent.
fn dark() -> egui::Visuals {
    let mut v = egui::Visuals::dark();
    let line = Color32::from_rgb(56, 63, 76);
    let text = Color32::from_rgb(214, 219, 228);
    v.panel_fill = Color32::from_rgb(33, 37, 46);
    v.window_fill = Color32::from_rgb(40, 45, 55);
    v.window_stroke = Stroke::new(1.0, line);
    v.extreme_bg_color = Color32::from_rgb(23, 26, 33);
    v.faint_bg_color = Color32::from_rgb(40, 45, 55);
    v.code_bg_color = Color32::from_rgb(40, 45, 55);
    v.hyperlink_color = Color32::from_rgb(110, 174, 255);
    v.selection.bg_fill = ACCENT;
    v.selection.stroke = Stroke::new(1.0, Color32::WHITE);
    v.widgets.noninteractive.bg_stroke = Stroke::new(1.0, line);
    v.widgets.noninteractive.fg_stroke.color = text;
    v.widgets.inactive.weak_bg_fill = Color32::from_rgb(48, 54, 66);
    v.widgets.inactive.bg_fill = Color32::from_rgb(58, 65, 79);
    v.widgets.inactive.fg_stroke.color = text;
    v.widgets.hovered.weak_bg_fill = Color32::from_rgb(62, 71, 88);
    v.widgets.hovered.bg_fill = Color32::from_rgb(66, 76, 94);
    v.widgets.hovered.bg_stroke = Stroke::new(1.0, ACCENT);
    v.widgets.active.weak_bg_fill = ACCENT;
    v.widgets.active.bg_fill = ACCENT;
    v.widgets.open.weak_bg_fill = Color32::from_rgb(48, 54, 66);
    rounded(&mut v);
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_choice_is_shown_and_keys_round_trip() {
        let ctx = egui::Context::default();
        apply(&ctx, Choice::Dark);
        assert_eq!(ctx.theme(), egui::Theme::Dark);
        assert_eq!(ctx.global_style().visuals.panel_fill, dark().panel_fill);
        apply(&ctx, Choice::Light);
        assert_eq!(ctx.theme(), egui::Theme::Light);
        assert!(!ctx.global_style().visuals.dark_mode);
        for c in Choice::ALL {
            assert_eq!(Choice::from_key(c.key()), Some(c));
        }
    }
}
