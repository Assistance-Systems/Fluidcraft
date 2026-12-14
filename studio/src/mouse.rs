// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mouse in 3D views, in the style you pick (Tools > Options > Mouse style): FluidCraft's own,
//! as in STAR-CCM+, or as in Fluent. A drag with a button (and Ctrl) turns the view, rolls it,
//! pans it or zooms it; the wheel always zooms about the cursor. The style is a preference of
//! Studio, not of the case.

use eframe::egui::{self, PointerButton, Pos2, Rect, Vec2};
use std::sync::atomic::{AtomicU8, Ordering};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum MouseStyle {
    /// Left-drag turns, right- or middle-drag pans, Ctrl+left-drag rolls.
    #[default]
    FluidCraft,
    /// Left-drag turns, Ctrl+left-drag rolls, middle-drag zooms, right-drag pans.
    StarCcm,
    /// Left-drag turns, middle-drag zooms, right-drag pans, Ctrl+left-drag rolls.
    Fluent,
}

impl MouseStyle {
    pub const ALL: [MouseStyle; 3] = [MouseStyle::FluidCraft, MouseStyle::StarCcm, MouseStyle::Fluent];

    pub fn label(self) -> &'static str {
        match self {
            MouseStyle::FluidCraft => "FluidCraft",
            MouseStyle::StarCcm => "STAR-CCM+",
            MouseStyle::Fluent => "Fluent",
        }
    }

    /// What each button does in this style, in one line.
    pub fn tip(self) -> &'static str {
        match self {
            MouseStyle::FluidCraft => "Left-drag turns the view, Ctrl+left-drag rolls it, right- or middle-drag pans, the wheel zooms.",
            MouseStyle::StarCcm => "Left-drag turns the view, Ctrl+left-drag rolls it, middle-drag zooms, right-drag pans, the wheel zooms.",
            MouseStyle::Fluent => "Left-drag turns the view, Ctrl+left-drag rolls it, middle-drag zooms, right-drag pans, the wheel zooms.",
        }
    }

    /// The name it is stored under.
    pub fn key(self) -> &'static str {
        match self {
            MouseStyle::FluidCraft => "fluidcraft",
            MouseStyle::StarCcm => "star-ccm+",
            MouseStyle::Fluent => "fluent",
        }
    }

    pub fn from_key(k: &str) -> Option<MouseStyle> {
        Self::ALL.into_iter().find(|s| s.key() == k)
    }

    fn code(self) -> u8 {
        Self::ALL.iter().position(|s| *s == self).unwrap_or(0) as u8
    }
}

/// What a drag does to the view.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Drag {
    Orbit,
    Roll,
    Pan,
    Zoom,
}

/// What dragging with `button` (and Ctrl held or not) does in `style`; nothing for a button the
/// style does not use.
pub fn drag_for(style: MouseStyle, button: PointerButton, ctrl: bool) -> Option<Drag> {
    match (style, button, ctrl) {
        (_, PointerButton::Primary, true) => Some(Drag::Roll),
        (_, PointerButton::Primary, false) => Some(Drag::Orbit),
        (MouseStyle::FluidCraft, PointerButton::Secondary | PointerButton::Middle, _) => Some(Drag::Pan),
        (MouseStyle::StarCcm | MouseStyle::Fluent, PointerButton::Secondary, _) => Some(Drag::Pan),
        (MouseStyle::StarCcm | MouseStyle::Fluent, PointerButton::Middle, _) => Some(Drag::Zoom),
        _ => None,
    }
}

static STYLE: AtomicU8 = AtomicU8::new(0);

/// The style every 3D view takes its mouse from (set from the preference).
pub fn style() -> MouseStyle {
    MouseStyle::ALL.get(STYLE.load(Ordering::Relaxed) as usize).copied().unwrap_or_default()
}

pub fn set_style(s: MouseStyle) {
    STYLE.store(s.code(), Ordering::Relaxed);
}

/// The hint line under a 3D view, for the style in use.
pub fn hint() -> &'static str {
    match style() {
        MouseStyle::FluidCraft => "left-drag to orbit, Ctrl+left-drag to roll, right-drag to pan, scroll to zoom, F or double-click to fit, R for the saved view",
        _ => "left-drag to orbit, Ctrl+left-drag to roll, middle-drag to zoom, right-drag to pan, scroll to zoom, F or double-click to fit, R for the saved view",
    }
}

/// Zoom by `s` scroll points about `at`, keeping the point under it where it is.
pub fn zoom_about(rect: Rect, at: Option<Pos2>, s: f32, zoom: &mut f32, pan: &mut Vec2, range: (f32, f32)) {
    let new = (*zoom * (s * 0.002).exp()).clamp(range.0, range.1);
    if let Some(m) = at {
        let k = new / *zoom;
        let from_centre = m - rect.center();
        *pan = from_centre - (from_centre - *pan) * k;
    }
    *zoom = new;
}

/// The angle (radians, clockwise on the screen) a pointer moving by `d` to `pos` turns about `c`.
pub fn roll_angle(c: Pos2, pos: Pos2, d: Vec2) -> f32 {
    let (a, b) = (pos - c, pos - d - c);
    if a.length() < 1.0 || b.length() < 1.0 {
        return 0.0;
    }
    let mut t = a.y.atan2(a.x) - b.y.atan2(b.x);
    if t > std::f32::consts::PI {
        t -= std::f32::consts::TAU;
    } else if t < -std::f32::consts::PI {
        t += std::f32::consts::TAU;
    }
    t
}

/// Turn, roll, pan and zoom a view from the mouse as the style says. `roll` is the view's roll
/// when it has one (else a Ctrl+left-drag turns it like a left-drag).
#[allow(clippy::too_many_arguments)]
pub fn input(ui: &egui::Ui, rect: Rect, resp: &egui::Response, yaw: &mut f32, pitch: &mut f32, roll: Option<&mut f32>, zoom: &mut f32, pan: &mut Vec2, range: (f32, f32)) {
    let style = style();
    let ctrl = ui.input(|i| i.modifiers.command || i.modifiers.ctrl);
    let mut roll = roll;
    for button in [PointerButton::Primary, PointerButton::Secondary, PointerButton::Middle] {
        if !resp.dragged_by(button) {
            continue;
        }
        let d = resp.drag_delta();
        match drag_for(style, button, ctrl) {
            Some(Drag::Roll) if roll.is_some() => {
                if let (Some(r), Some(p)) = (roll.as_deref_mut(), resp.interact_pointer_pos()) {
                    *r += roll_angle(rect.center(), p, d);
                }
            }
            Some(Drag::Orbit | Drag::Roll) => {
                *yaw += d.x * 0.01;
                *pitch = (*pitch - d.y * 0.01).clamp(-1.55, 1.55);
            }
            Some(Drag::Pan) => *pan += d,
            Some(Drag::Zoom) => zoom_about(rect, resp.interact_pointer_pos(), -d.y * 2.0, zoom, pan, range),
            None => {}
        }
    }
    if resp.hovered() {
        let s = ui.input(|i| i.smooth_scroll_delta.y);
        if s != 0.0 {
            zoom_about(rect, resp.hover_pos(), s, zoom, pan, range);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use PointerButton::*;

    #[test]
    fn every_style_turns_with_the_left_button_and_rolls_with_ctrl() {
        for s in MouseStyle::ALL {
            assert_eq!(drag_for(s, Primary, false), Some(Drag::Orbit));
            assert_eq!(drag_for(s, Primary, true), Some(Drag::Roll));
        }
    }

    #[test]
    fn the_middle_button_pans_in_fluidcraft_and_zooms_in_star_and_fluent() {
        assert_eq!(drag_for(MouseStyle::FluidCraft, Middle, false), Some(Drag::Pan));
        assert_eq!(drag_for(MouseStyle::FluidCraft, Secondary, false), Some(Drag::Pan));
        for s in [MouseStyle::StarCcm, MouseStyle::Fluent] {
            assert_eq!(drag_for(s, Middle, false), Some(Drag::Zoom));
            assert_eq!(drag_for(s, Secondary, false), Some(Drag::Pan));
        }
        assert_eq!(drag_for(MouseStyle::StarCcm, Extra1, false), None);
    }

    #[test]
    fn the_style_is_kept_for_every_view() {
        set_style(MouseStyle::Fluent);
        assert_eq!(style(), MouseStyle::Fluent);
        assert!(hint().contains("middle-drag to zoom"));
        set_style(MouseStyle::FluidCraft);
        assert_eq!(style(), MouseStyle::FluidCraft);
        assert!(hint().contains("right-drag to pan"));
    }

    #[test]
    fn rolling_follows_the_pointer_round_the_middle() {
        let c = Pos2::new(100.0, 100.0);
        // moving right along the top of the view turns clockwise on the screen
        let t = roll_angle(c, Pos2::new(110.0, 50.0), Vec2::new(10.0, 0.0));
        assert!(t > 0.0, "{t}");
        let back = roll_angle(c, Pos2::new(100.0, 50.0), Vec2::new(-10.0, 0.0));
        assert!(back < 0.0);
        // at the very middle there is no angle
        assert_eq!(roll_angle(c, c, Vec2::new(1.0, 0.0)), 0.0);
    }

    #[test]
    fn zooming_keeps_the_point_under_the_cursor() {
        let rect = Rect::from_min_size(Pos2::ZERO, Vec2::new(200.0, 100.0));
        let (mut zoom, mut pan) = (1.0, Vec2::ZERO);
        let at = Pos2::new(150.0, 70.0);
        zoom_about(rect, Some(at), 100.0, &mut zoom, &mut pan, (0.1, 10.0));
        assert!(zoom > 1.0);
        // the point that was under the cursor (offset 50,20 from the centre) is still there
        let before = Vec2::new(50.0, 20.0);
        let after = before * zoom + pan;
        assert!((after - before).length() < 1e-3, "{after:?}");
        zoom_about(rect, None, 1e6, &mut zoom, &mut pan, (0.1, 10.0));
        assert_eq!(zoom, 10.0);
    }
}
