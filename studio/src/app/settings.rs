// SPDX-License-Identifier: AGPL-3.0-or-later
//! Settings (File > Settings…, Tools > Settings…, the cog at the top right, Ctrl+,): every
//! preference of Studio in one window, a page per kind, instead of spread over the View, Tools
//! and Help menus (SolidCraft: Settings; STAR-CCM+: Tools > Options). The Units window, the
//! Keyboard shortcuts window and the old Options window all open this window at their page.
//! These are preferences of Studio, kept between sessions, not of the case; only the units can be
//! saved with a case, and the Units page says so.

use super::Studio;
use eframe::egui::{self, RichText};

/// A page of Settings.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Page {
    #[default]
    Appearance,
    Views,
    Units,
    Keyboard,
}

impl Page {
    pub const ALL: [Page; 4] = [Page::Appearance, Page::Views, Page::Units, Page::Keyboard];

    pub fn title(self) -> &'static str {
        match self {
            Page::Appearance => "Appearance",
            Page::Views => "3D views and mouse",
            Page::Units => "Units",
            Page::Keyboard => "Keyboard",
        }
    }

    /// What the page holds, under its name in the list.
    pub fn about(self) -> &'static str {
        match self {
            Page::Appearance => "Theme, description strip, Output panel",
            Page::Views => "Mouse buttons, layout, linked cameras",
            Page::Units => "SI, mm and km/h, US, per quantity",
            Page::Keyboard => "Every shortcut and where it works",
        }
    }

    /// Words the page answers to, for the search line.
    fn words(self) -> &'static str {
        match self {
            Page::Appearance => "theme dark light colour color look description strip help output panel log messages",
            Page::Views => "mouse orbit pan zoom rotate buttons star solidworks cad 3d view layout split link cameras reset",
            Page::Units => "units unit system si us metric imperial mm km/h knots feet inches celsius fahrenheit",
            Page::Keyboard => "keyboard shortcuts keys hotkeys keymap bindings",
        }
    }

    /// Whether the page fits what is typed in the search line.
    pub fn matches(self, query: &str) -> bool {
        let q = query.trim().to_lowercase();
        q.is_empty() || q.split_whitespace().all(|w| self.title().to_lowercase().contains(w) || self.about().to_lowercase().contains(w) || self.words().contains(w))
    }
}

/// The window's state.
#[derive(Default)]
pub struct Settings {
    pub open: bool,
    pub page: Page,
    query: String,
}

impl Settings {
    /// Open the window at `page`.
    pub fn open_at(&mut self, page: Page) {
        self.open = true;
        self.page = page;
        self.query.clear();
    }
}

impl Studio {
    /// The Units, Keyboard shortcuts and Options windows are pages of Settings now: whatever
    /// asked for one of them opens Settings there.
    pub(super) fn route_to_settings(&mut self) {
        if std::mem::take(&mut self.units_window.open) {
            self.settings.open_at(Page::Units);
        }
        if std::mem::take(&mut self.keys_window.open) {
            self.settings.open_at(Page::Keyboard);
        }
        if std::mem::take(&mut self.options_open) {
            self.settings.open_at(Page::Views);
        }
    }

    pub(super) fn settings_window(&mut self, ctx: &egui::Context) {
        self.route_to_settings();
        if !self.settings.open {
            return;
        }
        let mut open = true;
        let mut err = None;
        egui::Window::new("Settings")
            .open(&mut open)
            .default_size([760.0, 520.0])
            .pivot(egui::Align2::CENTER_CENTER)
            .default_pos(ctx.content_rect().center())
            .collapsible(false)
            .show(ctx, |ui| {
                ui.horizontal_top(|ui| {
                    ui.vertical(|ui| {
                        ui.set_width(200.0);
                        ui.add(egui::TextEdit::singleline(&mut self.settings.query).hint_text("Search settings").desired_width(f32::INFINITY));
                        ui.add_space(6.0);
                        let shown: Vec<Page> = Page::ALL.into_iter().filter(|p| p.matches(&self.settings.query)).collect();
                        if shown.is_empty() {
                            ui.weak("No setting fits those words. Ctrl+K searches the whole of Studio.");
                        }
                        // with a search, the first page that fits is the one shown
                        if !shown.is_empty() && !shown.contains(&self.settings.page) {
                            self.settings.page = shown[0];
                        }
                        for p in shown {
                            let chosen = self.settings.page == p;
                            let r = ui.add(egui::Button::selectable(chosen, RichText::new(p.title()).strong()).min_size(egui::vec2(ui.available_width(), 0.0)));
                            if r.clicked() {
                                self.settings.page = p;
                            }
                            ui.label(RichText::new(p.about()).small().weak());
                            ui.add_space(4.0);
                        }
                        ui.add_space(12.0);
                        ui.label(RichText::new("Kept on this computer between sessions, not in the case.").small().weak());
                    });
                    ui.separator();
                    ui.vertical(|ui| {
                        egui::ScrollArea::vertical().id_salt("settings_page").max_height(560.0).auto_shrink([false, true]).show(ui, |ui| {
                            ui.heading(self.settings.page.title());
                            ui.add_space(4.0);
                            match self.settings.page {
                                Page::Appearance => self.appearance_page(ui),
                                Page::Views => self.views_page(ui),
                                Page::Units => err = crate::unitswindow::body(ui, &mut self.session),
                                Page::Keyboard => crate::keys::list(ui),
                            }
                        });
                    });
                });
            });
        if let Some(e) = err {
            self.error(e);
        }
        self.settings.open = open;
    }

    fn appearance_page(&mut self, ui: &mut egui::Ui) {
        ui.strong("Theme");
        ui.horizontal(|ui| {
            for c in crate::theme::Choice::ALL {
                if ui.selectable_label(self.prefs.theme == c, c.label()).clicked() {
                    self.prefs.theme = c;
                    crate::theme::apply(ui.ctx(), c);
                }
            }
        });
        ui.add_space(10.0);
        ui.strong("Panels");
        ui.menu_button(format!("Workspace · {}", self.prefs.workspace.label()), |ui| self.workspace_options(ui));
        ui.checkbox(&mut self.prefs.description, "Description strip under the properties")
            .on_hover_text("Explains the field under the mouse or being typed in, with the STAR-CCM+ and Fluent names");
        ui.checkbox(&mut self.prefs.output_open, "Output panel open")
            .on_hover_text("Every message of this session. While it is closed, the status bar shows its latest line; an error opens it");
        ui.add_space(10.0);
        ui.strong("Updates");
        ui.checkbox(&mut self.prefs.check_updates, "Tell me when a newer version is out")
            .on_hover_text("At start, Studio asks GitHub for the latest release. Nothing about you or your cases is sent, and nothing is downloaded: the note links to the release page");
        ui.horizontal(|ui| {
            if ui.add_enabled(!self.update_check.running(), egui::Button::new("Check now")).clicked() {
                self.prefs.skipped_update.clear();
                self.update_check.start(ui.ctx(), true);
            }
            if let Some(m) = &self.update_check.message {
                ui.weak(m);
            }
        });
    }

    fn views_page(&mut self, ui: &mut egui::Ui) {
        ui.strong("Mouse style");
        ui.weak("What the mouse buttons do in the 3D views.");
        for s in crate::mouse::MouseStyle::ALL {
            if ui.radio(self.prefs.mouse == s, s.label()).on_hover_text(s.tip()).clicked() {
                self.prefs.set_mouse(s);
            }
        }
        ui.label(RichText::new(self.prefs.mouse.tip()).weak());
        ui.add_space(10.0);
        ui.strong("Layout");
        let keys = self.tab_keys();
        ui.horizontal_wrapped(|ui| {
            for p in crate::layout::Preset::ALL {
                if ui.selectable_label(self.layout.preset == p, p.label()).clicked() {
                    self.layout.set_preset(p, &keys);
                    self.follow_focus();
                }
            }
        });
        let two = !self.layout.is_single();
        ui.add_enabled(two, egui::Checkbox::new(&mut self.layout.link_cameras, "Link cameras"))
            .on_hover_text("Two scenes turn, pan and zoom together")
            .on_disabled_hover_text("Needs two views: pick a split layout first");
        if ui.button("Reset layout").on_hover_text("One view, as when Studio starts").clicked() {
            self.reset_layout();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_search_line_finds_the_page_of_a_setting() {
        assert!(Page::Views.matches("mouse"));
        assert!(Page::Appearance.matches("dark"));
        assert!(Page::Units.matches("km/h"));
        assert!(Page::Keyboard.matches("shortcuts"));
        assert!(!Page::Keyboard.matches("mouse"));
        assert!(Page::ALL.iter().all(|p| p.matches("")));
    }
}
