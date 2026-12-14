// SPDX-License-Identifier: AGPL-3.0-or-later
//! The banner over the work area that offers back work lost when FluidCraft stopped
//! unexpectedly. However many sessions left work behind, it stays a few rows high: the newest
//! ones, the rest behind "Show all" in a list that scrolls, and "Discard all…", which asks first.

use eframe::egui;

/// Rows shown before "Show all".
pub const NEWEST: usize = 3;
/// The list's height at most, in points; the rest scrolls.
const LIST_HEIGHT: f32 = 130.0;

/// What the banner asked for, by the entry's id.
#[derive(Clone, Debug, PartialEq)]
pub enum Act {
    Restore(String),
    Discard(String),
    /// Every entry, confirmed.
    DiscardAll,
}

#[derive(Default)]
pub struct Banner {
    all: bool,
    asking: bool,
}

impl Banner {
    /// "Discard all?" is up (it has the keys).
    pub fn asking(&self) -> bool {
        self.asking
    }

    /// `entries` is (id, what it is), newest first.
    pub fn show(&mut self, ui: &mut egui::Ui, entries: &[(String, String)]) -> Option<Act> {
        let mut act = None;
        let n = entries.len();
        if n < 2 {
            self.asking = false;
            for (id, what) in entries {
                let text = egui::RichText::new(format!("Unsaved work was found from a session that stopped unexpectedly: {what}.")).color(crate::preflight::WARN);
                row(ui, id, text, &mut act);
            }
            return act;
        }
        ui.horizontal_wrapped(|ui| {
            ui.colored_label(crate::preflight::WARN, format!("Unsaved work was found from {n} sessions that stopped unexpectedly."));
            if n > NEWEST && ui.button(if self.all { "Show the newest only".to_string() } else { format!("Show all {n}") }).clicked() {
                self.all = !self.all;
            }
            if ui.button("Discard all…").on_hover_text("Throw all of it away (asks first)").clicked() {
                self.asking = true;
            }
        });
        let shown = if self.all { n } else { n.min(NEWEST) };
        // (min_scrolled_height: the panel offers the height it had last frame, which would keep
        // an opened list as low as the folded one)
        egui::ScrollArea::vertical().id_salt("recovered_work").max_height(LIST_HEIGHT).min_scrolled_height(LIST_HEIGHT).auto_shrink([false, true]).show(ui, |ui| {
            for (id, what) in &entries[..shown] {
                row(ui, id, what.into(), &mut act);
            }
        });
        if self.asking {
            self.ask(ui.ctx(), n, &mut act);
        }
        act
    }

    /// "Discard all?" with the count, and Cancel.
    fn ask(&mut self, ctx: &egui::Context, n: usize, act: &mut Option<Act>) {
        let mut answer = None;
        let m = egui::Modal::new(egui::Id::unique("discard all recovered work")).show(ctx, |ui| {
            ui.set_width(400.0);
            ui.heading("Discard all recovered work?");
            ui.add_space(4.0);
            ui.label(format!("The autosaved work of all {n} sessions is thrown away, and that cannot be undone. Case files you have saved are not touched."));
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                if ui.button(format!("Discard all {n}")).clicked() {
                    answer = Some(true);
                }
                if ui.button("Cancel").clicked() {
                    answer = Some(false);
                }
            });
        });
        if answer == Some(true) {
            *act = Some(Act::DiscardAll);
        }
        if answer.is_some() || m.should_close() {
            self.asking = false;
        }
    }
}

/// One entry: what it is, Restore and Discard.
fn row(ui: &mut egui::Ui, id: &str, what: egui::RichText, act: &mut Option<Act>) {
    ui.horizontal_wrapped(|ui| {
        ui.label(what);
        if ui.button("Restore").on_hover_text("Open the autosaved case (Undo brings the current one back)").clicked() {
            *act = Some(Act::Restore(id.to_string()));
        }
        if ui.button("Discard").on_hover_text("Throw the autosaved work away").clicked() {
            *act = Some(Act::Discard(id.to_string()));
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Event, PointerButton, Pos2, Rect};

    /// The window Studio's screenshot of fifteen old entries was taken at, less the tree.
    const SCREEN: egui::Vec2 = egui::vec2(1000.0, 860.0);
    /// The most of the window the banner may take.
    const MOST: f32 = SCREEN.y * 0.25;

    struct Win {
        ctx: egui::Context,
        banner: Banner,
        entries: Vec<(String, String)>,
        t: f64,
    }

    struct Frame {
        /// The texts that can be seen, with where.
        text: Vec<(String, Pos2)>,
        height: f32,
        act: Option<Act>,
    }

    impl Frame {
        fn find(&self, t: &str) -> Option<Pos2> {
            self.text.iter().find(|(x, _)| x == t).map(|(_, p)| *p)
        }
        fn at(&self, t: &str) -> Pos2 {
            self.find(t).unwrap_or_else(|| panic!("{t:?} not seen: {:?}", self.text))
        }
        fn count(&self, t: &str) -> usize {
            self.text.iter().filter(|(x, _)| x == t).count()
        }
        /// The row of case `k`, and the `button` on it.
        fn on_row(&self, k: usize, button: &str) -> Pos2 {
            let y = self.text.iter().find(|(x, _)| x.contains(&what(k))).unwrap_or_else(|| panic!("case {k} not seen: {:?}", self.text)).1.y;
            self.text
                .iter()
                .filter(|(x, _)| x == button)
                .map(|(_, p)| *p)
                .find(|p| (p.y - y).abs() < 10.0)
                .unwrap_or_else(|| panic!("no {button} beside case {k}: {:?}", self.text))
        }
        fn sees(&self, k: usize) -> bool {
            self.text.iter().any(|(x, _)| x.contains(&what(k)))
        }
    }

    fn what(k: usize) -> String {
        format!("case-{k}.fluidcraft.toml, ")
    }

    impl Win {
        /// `n` entries, case 0 the newest.
        fn new(n: usize) -> Win {
            let entries = (0..n).map(|k| (format!("id{k}"), format!("{}{k} h ago, last change boundary.set", what(k)))).collect();
            Win { ctx: egui::Context::default(), banner: Banner::default(), entries, t: 0.0 }
        }

        fn frame(&mut self, events: Vec<Event>) -> Frame {
            fn walk(s: &egui::Shape, clip: Rect, out: &mut Vec<(String, Pos2)>) {
                match s {
                    egui::Shape::Text(t) => {
                        let p = t.pos + t.galley.size() / 2.0;
                        if clip.contains(p) {
                            out.push((t.galley.text().to_string(), p));
                        }
                    }
                    egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, clip, out)),
                    _ => {}
                }
            }
            self.t += 0.1;
            let input = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, SCREEN)), time: Some(self.t), events, ..Default::default() };
            let (mut height, mut act) = (0.0, None);
            let mut out = self.ctx.run_ui(input, |ui| {
                let r = egui::Panel::top("recovery").show(ui, |ui| self.banner.show(ui, &self.entries));
                (height, act) = (r.response.rect.height(), r.inner);
            });
            let mut text = vec![];
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, c.clip_rect, &mut text));
            out.drop_without_applying_deltas();
            Frame { text, height, act }
        }

        /// The banner once it has come to rest.
        fn settle(&mut self) -> Frame {
            for _ in 0..30 {
                self.frame(vec![]);
            }
            self.frame(vec![])
        }

        fn click(&mut self, pos: Pos2) -> Option<Act> {
            let button = |pressed| Event::PointerButton { pos, button: PointerButton::Primary, pressed, modifiers: Default::default() };
            let mut acts = vec![];
            for e in [Event::PointerMoved(pos), button(true), button(false)] {
                acts.extend(self.frame(vec![e]).act);
            }
            acts.extend(self.frame(vec![]).act);
            assert!(acts.len() <= 1, "{acts:?}");
            acts.pop()
        }

        /// Turn the wheel over `pos`; positive `down` goes further down the list.
        fn scroll(&mut self, pos: Pos2, down: f32) -> Frame {
            let wheel = Event::MouseWheel {
                unit: egui::MouseWheelUnit::Point,
                delta: egui::vec2(0.0, -down),
                phase: egui::TouchPhase::Move,
                source: egui::MouseWheelSource::Wheel,
                modifiers: Default::default(),
            };
            self.frame(vec![Event::PointerMoved(pos)]);
            self.frame(vec![wheel]);
            self.settle()
        }
    }

    #[test]
    fn the_banner_stays_low_however_many_sessions_left_work() {
        for n in [1, 3, 4, 15, 200] {
            let mut w = Win::new(n);
            let f = w.settle();
            assert!(f.height <= MOST, "{n} entries: {} points", f.height);
            assert_eq!(f.count("Restore"), n.min(NEWEST), "{n} entries: {:?}", f.text);
            assert!(f.sees(0), "the newest is shown");
            if n > NEWEST {
                assert!(!f.sees(NEWEST), "{n} entries");
                w.click(f.at(&format!("Show all {n}")));
                let f = w.settle();
                assert!(f.height <= MOST, "all of {n}: {} points", f.height);
                assert!(f.sees(NEWEST), "all of {n}: {:?}", f.text);
                w.click(f.at("Show the newest only"));
                let f = w.settle();
                assert!(!f.sees(NEWEST), "{n} entries, folded again");
            }
        }
    }

    #[test]
    fn every_entry_can_be_restored_or_discarded() {
        let mut w = Win::new(15);
        let f = w.settle();
        w.click(f.at("Show all 15"));
        let f = w.settle();
        assert!(!f.sees(14), "the oldest is further down the list");
        assert_eq!(w.click(f.on_row(1, "Restore")), Some(Act::Restore("id1".into())));
        let over = f.on_row(1, "Restore");
        let f = w.scroll(over, 2000.0);
        assert!(f.sees(14), "{:?}", f.text);
        assert_eq!(w.click(f.on_row(14, "Discard")), Some(Act::Discard("id14".into())));
        assert_eq!(w.click(f.on_row(14, "Restore")), Some(Act::Restore("id14".into())));
    }

    #[test]
    fn discard_all_asks_first() {
        let mut w = Win::new(15);
        let f = w.settle();
        assert_eq!(w.click(f.at("Discard all…")), None);
        assert!(w.banner.asking());
        let f = w.settle();
        assert!(f.text.iter().any(|(t, _)| t.contains("15 sessions") && t.contains("cannot be undone")), "{:?}", f.text);
        assert_eq!(w.click(f.at("Cancel")), None);
        assert!(!w.banner.asking());
        let f = w.settle();
        assert_eq!(w.click(f.at("Discard all…")), None);
        let f = w.settle();
        assert_eq!(w.click(f.at("Discard all 15")), Some(Act::DiscardAll));
        assert!(!w.banner.asking());
    }

    #[test]
    fn one_entry_needs_no_list() {
        let mut w = Win::new(1);
        let f = w.settle();
        assert_eq!(f.find("Discard all…"), None);
        assert!(f.text.iter().any(|(t, _)| t.starts_with("Unsaved work was found from a session") && t.contains(&what(0))), "{:?}", f.text);
        assert_eq!(w.click(f.at("Discard")), Some(Act::Discard("id0".into())));
    }
}
