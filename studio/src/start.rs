// SPDX-License-Identifier: AGPL-3.0-or-later
//! The start page, shown when Studio starts without a case and from File > Start page: new
//! cases from the templates, Open case…, the recent cases and any work recovered after a crash.

use crate::examples::{preview_texture, Example};
use crate::newcase::{card, Form, EMPTY};
use crate::recent::{split, RecentCases};
use eframe::egui::{self, RichText};
use std::path::PathBuf;

/// What the start page asked for.
#[derive(Clone, Debug, PartialEq)]
pub enum StartAct {
    /// A new case from template `k` of the forms (`None`: the empty case).
    New(Option<usize>),
    Open,
    OpenRecent(PathBuf),
    /// Open example `k` of the examples (from a copy in the user's folder).
    OpenExample(usize),
    Forget(PathBuf),
    /// Pin the case to the top of the list (`true`) or unpin it.
    Pin(PathBuf, bool),
    /// Restore or discard recovered work, by its id.
    Restore(String),
    Discard(String),
    /// Back to the case that is open.
    Back,
    /// Read tutorial `k` (a place in [`crate::help::TUTORIALS`]).
    Tutorial(usize),
    /// Read the user guide.
    Guide,
}

/// A card with the example's picture, title and description.
fn example_card(ui: &mut egui::Ui, e: &Example) -> egui::Response {
    let width = 266.0;
    // its size is known only once it is drawn: too late for the row to wrap by itself
    crate::app::keep_together(ui, width + 18.0);
    let v = ui.visuals();
    let (fill, stroke) = (v.faint_bg_color, v.widgets.noninteractive.bg_stroke);
    let shown = egui::Frame::new().fill(fill).stroke(stroke).corner_radius(6.0).inner_margin(8.0).show(ui, |ui| {
        ui.vertical(|ui| {
            ui.set_width(width);
            let (w, h) = (width, width * 9.0 / 16.0);
            match e.preview.as_ref().and_then(|p| preview_texture(ui.ctx(), p)) {
                Some(t) => {
                    ui.add(egui::Image::new(&t).fit_to_exact_size(egui::vec2(w, h)).corner_radius(4.0));
                }
                None => {
                    let (r, _) = ui.allocate_exact_size(egui::vec2(w, h), egui::Sense::hover());
                    ui.painter().rect_filled(r, 4.0, ui.visuals().extreme_bg_color);
                }
            }
            ui.add_space(4.0);
            ui.label(RichText::new(&e.title).strong().size(15.0));
            ui.label(RichText::new(&e.description).weak());
        });
    });
    let r = shown.response.interact(egui::Sense::click());
    if r.hovered() {
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
    }
    r
}

fn section(ui: &mut egui::Ui, title: &str) {
    ui.add_space(22.0);
    ui.label(RichText::new(title).size(17.0).strong());
    ui.add_space(6.0);
}

/// Draw the start page. `recovered` is (id, what it is) of work lost in a crash; `has_case`
/// offers the way back to the open case; `last_error` (a case or a dropped file that could not
/// be opened) is shown under the title, as the page hides the log.
pub fn show(ui: &mut egui::Ui, app_icon: egui::TextureId, forms: &[Form], examples: &[Example], recent: &RecentCases, recovered: &[(String, String)], has_case: bool, last_error: Option<&str>) -> Option<StartAct> {
    let mut act = None;
    egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
        // three examples to a row, where the window has room for them
        let width = ui.available_width().min(880.0);
        let pad = ((ui.available_width() - width) / 2.0).max(0.0);
        ui.horizontal_top(|ui| {
            ui.add_space(pad);
            ui.vertical(|ui| {
                ui.set_width(width);
                ui.add_space(30.0);
                ui.horizontal(|ui| {
                    ui.image((app_icon, egui::vec2(40.0, 40.0)));
                    ui.label(RichText::new("FluidCraft Studio").size(28.0).strong());
                    if has_case {
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if ui.button("Back to the case").clicked() {
                                act = Some(StartAct::Back);
                            }
                        });
                    }
                });
                ui.label(RichText::new("Set up, run and look at flow simulations.").weak().size(15.0));
                ui.add_space(10.0);
                // above the examples: a few rows of them push what comes after out of the window
                ui.horizontal_wrapped(|ui| {
                    let mut button = |label: &str, key, hint: &str| ui.add(egui::Button::new(label).shortcut_text(crate::keys::text(ui.ctx(), key))).on_hover_text(hint).clicked();
                    if button("New case…", crate::keys::Do::NewCase, "Start a case from a template, or an empty one") {
                        act = Some(StartAct::New(Some(0)));
                    }
                    if button("Open case…", crate::keys::Do::OpenCase, "Open a case file (*.fluidcraft.toml)") {
                        act = Some(StartAct::Open);
                    }
                });
                if let Some(e) = last_error {
                    ui.add_space(8.0);
                    ui.colored_label(crate::preflight::ERR, e);
                }
                // one's own work before the examples: what a crash left, then the cases used last
                if !recovered.is_empty() {
                    section(ui, "Recovered work");
                    ui.weak("Unsaved work from a session that stopped unexpectedly.");
                    ui.add_space(4.0);
                    for (id, what) in recovered {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(what);
                            if ui.button("Restore").on_hover_text("Open the autosaved case").clicked() {
                                act = Some(StartAct::Restore(id.clone()));
                            }
                            if ui.button("Discard").on_hover_text("Throw the autosaved work away").clicked() {
                                act = Some(StartAct::Discard(id.clone()));
                            }
                        });
                    }
                }
                if !recent.is_empty() {
                    section(ui, "Recent cases");
                    for e in recent.entries() {
                        let (p, there) = (e.path.clone(), e.there);
                        let (name, dir) = split(&p);
                        let r = ui
                            .horizontal_wrapped(|ui| {
                                if e.pinned {
                                    crate::icons::pin(ui);
                                }
                                let t = if there { RichText::new(&name).strong() } else { RichText::new(&name).weak() };
                                let r = ui.add(egui::Button::new(t).frame(false));
                                ui.label(RichText::new(&dir).weak().small());
                                if !there {
                                    ui.label(RichText::new("not found").color(crate::preflight::WARN).small());
                                }
                                r
                            })
                            .inner;
                        let r = if there {
                            r.on_hover_text(format!("{}\nClick to open", e.hover()))
                        } else {
                            r.on_hover_text(format!("{}\nRight-click to remove it from the list.", e.hover()))
                        };
                        if r.clicked() && there {
                            act = Some(StartAct::OpenRecent(p.clone()));
                        }
                        r.context_menu(|ui| {
                            if ui.add_enabled(there, egui::Button::new("Open")).clicked() {
                                act = Some(StartAct::OpenRecent(p.clone()));
                                ui.close();
                            }
                            if ui.button(if e.pinned { "Unpin" } else { "Pin to the top" }).on_hover_text("A pinned case stays on top of the list and does not drop off").clicked()
                            {
                                act = Some(StartAct::Pin(p.clone(), !e.pinned));
                                ui.close();
                            }
                            if ui.button("Remove from list").clicked() {
                                act = Some(StartAct::Forget(p.clone()));
                                ui.close();
                            }
                        });
                    }
                }

                if !examples.is_empty() {
                    section(ui, "Try an example");
                    ui.weak("Ready to run in a few minutes, with the pictures already set up. Press Run, then open the scenes.");
                    ui.add_space(6.0);
                    crate::app::cards(ui, |ui| {
                        for (k, e) in examples.iter().enumerate() {
                            let card = example_card(ui, e).on_hover_ui(|ui| {
                                ui.label(crate::examples::on_click());
                            });
                            if card.clicked() {
                                act = Some(StartAct::OpenExample(k));
                            }
                        }
                    });
                }

                section(ui, "Learn");
                ui.horizontal_wrapped(|ui| {
                    for (k, t) in crate::help::TUTORIALS.iter().enumerate() {
                        if ui.button(format!("Tutorial {k}: {}", t.title())).on_hover_text("A lesson that does one case from the start, step by step; opens inside Studio").clicked() {
                            act = Some(StartAct::Tutorial(k));
                        }
                    }
                    if ui.button("User guide").on_hover_text("Every setting, one by one (Help > User guide)").clicked() {
                        act = Some(StartAct::Guide);
                    }
                });

                section(ui, "New case");
                crate::app::cards(ui, |ui| {
                    for (k, f) in forms.iter().enumerate() {
                        if card(ui, &f.title, &f.purpose, false, 250.0).on_hover_text("Pick it, then fill in its inputs").clicked() {
                            act = Some(StartAct::New(Some(k)));
                        }
                    }
                    if card(ui, "Empty case", EMPTY, false, 250.0).clicked() {
                        act = Some(StartAct::New(None));
                    }
                });
                ui.add_space(30.0);
            });
        });
    });
    act
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What the page of a window `wide` pixels wide shows and what of it ends past the window, with
    /// seven examples and these cases of one's own.
    fn page(wide: f32, recent: &RecentCases, recovered: &[(String, String)]) -> (Vec<(String, egui::Pos2)>, Vec<String>) {
        let mut s = fluidcraft_api::Session::default();
        let forms = crate::newcase::forms(&fluidcraft_api::execute(&mut s, "template.list", serde_json::json!({})).unwrap().json);
        let example = |k: usize| Example {
            title: format!("Example {k}"),
            description: "What there is to see, and about how many cells it has. A few minutes.".into(),
            folder: PathBuf::new(),
            case_file: PathBuf::new(),
            preview: None,
        };
        let examples: Vec<Example> = (1..8).map(example).collect();
        let draw = |ui: &mut egui::Ui| {
            show(ui, egui::TextureId::default(), &forms, &examples, recent, recovered, true, None);
        };
        (crate::app::texts_on(wide, draw), crate::app::past_the_window(wide, draw))
    }

    /// Where the page has the text `t` (its first place), from the top.
    fn top(texts: &[(String, egui::Pos2)], t: &str) -> f32 {
        texts.iter().find(|x| x.0 == t).unwrap_or_else(|| panic!("no {t:?} on the page: {texts:?}")).1.y
    }

    /// All the cards are in sight: more examples than a window has room for in a row go on below.
    #[test]
    fn the_cards_go_on_below_where_the_window_ends() {
        for wide in [600.0, 900.0, 1440.0] {
            let (texts, past) = page(wide, &RecentCases::default(), &[]);
            assert!(past.is_empty(), "{wide} wide: {past:?}");
            // each row right below the one before, with no empty screen between them
            let mut tops: Vec<i32> = texts.iter().filter(|t| t.0.starts_with("Example ")).map(|t| t.1.y as i32).collect();
            tops.dedup();
            assert!(tops.len() > 1 && tops.windows(2).all(|t| (200..300).contains(&(t[1] - t[0]))), "{wide} wide: {tops:?}");
            // the package's three examples fill one row of a window of ordinary size
            let first = texts.iter().filter(|t| t.0.starts_with("Example ") && t.1.y as i32 == tops[0]).count();
            assert!(wide < 1440.0 || first == 3, "{wide} wide: {first} in the first row");
            // a case of one's own is started or opened above them, without scrolling
            for b in ["New case…", "Open case…"] {
                assert!(top(&texts, b) < tops[0] as f32, "{wide} wide: {b}, the examples from {}", tops[0]);
            }
        }
    }

    /// One's own work stands above the examples, where it is seen without scrolling: what a crash
    /// left, then the cases used last. A page with none of it goes straight to the examples.
    #[test]
    fn ones_own_work_comes_before_the_examples() {
        let mut recent = RecentCases::default();
        let folder = PathBuf::from("a folder with a rather long name").join("under another folder with a long name").join("and a third one");
        for name in ["car", "wing"] {
            recent.push(&folder.join(format!("{name}.fluidcraft.toml")));
        }
        let recovered = [("1".to_string(), "car.fluidcraft.toml, 5 min ago".to_string())];
        for wide in [600.0, 900.0, 1440.0] {
            let (texts, past) = page(wide, &recent, &recovered);
            assert!(past.is_empty(), "{wide} wide: {past:?}");
            let order = ["Open case…", "Recovered work", "Restore", "Recent cases", "wing.fluidcraft.toml", "car.fluidcraft.toml", "Try an example"];
            let tops = order.map(|t| top(&texts, t));
            assert!(tops.windows(2).all(|t| t[0] < t[1]) && tops[6] < 500.0, "{wide} wide: {tops:?}");
            let (texts, _) = page(wide, &RecentCases::default(), &[]);
            assert!(!texts.iter().any(|t| t.0 == "Recovered work" || t.0 == "Recent cases"), "{texts:?}");
        }
    }
}
