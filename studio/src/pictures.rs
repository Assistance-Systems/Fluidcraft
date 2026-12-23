// SPDX-License-Identifier: AGPL-3.0-or-later
//! A field scene's Save a picture every (STAR-CCM+: the scene's hardcopy update; Fluent: a
//! solution animation saved as pictures): while the case runs, a PNG file of the scene every so
//! many steps or seconds of simulated time, in the run's folder. The panel hands the changed
//! setting back to be set through `object.set`, also while the case runs.

use eframe::egui;
use fluidcraft_case::scene::{Hardcopy, PictureUnit};

/// The check box with its interval, and the pictures' size. Returns the setting changed (None:
/// no pictures). A number counts when you let go of it or leave its box, so a drag is one
/// change (one undo step).
pub fn ui(ui: &mut egui::Ui, scene: &str, now: Option<Hardcopy>) -> Option<Option<Hardcopy>> {
    let id = ui.make_persistent_id(("save a picture every", scene));
    let mut draft: Hardcopy = ui.data(|d| d.get_temp(id)).or(now).unwrap_or_default();
    let mut on = now.is_some();
    let mut commit = false;
    let help = fluidcraft_api::glossary::lookup("Save a picture every").map(fluidcraft_api::glossary::tooltip).unwrap_or_default();
    crate::app::in_row(ui, |ui| {
        commit |= ui.checkbox(&mut on, "Save a picture every").on_hover_text(help).changed();
        if !on {
            ui.disable();
        }
        let steps = draft.unit == PictureUnit::Steps;
        let r = ui.add(egui::DragValue::new(&mut draft.every).speed(if steps { 1.0 } else { 0.01 }).range((if steps { 1.0 } else { 0.0 })..=f64::MAX));
        commit |= settled(&r);
        commit |= ui.selectable_value(&mut draft.unit, PictureUnit::Steps, "steps").on_hover_text("time steps (iterations of a steady run)").changed();
        commit |= ui.selectable_value(&mut draft.unit, PictureUnit::SimSeconds, "s simulated").on_hover_text("seconds of physical time in the simulation").changed();
    });
    if draft.unit == PictureUnit::Steps {
        draft.every = draft.every.round().max(1.0);
    }
    if on {
        crate::app::in_row(ui, |ui| {
            ui.label("Size");
            let r = ui.add(egui::DragValue::new(&mut draft.width).range(64..=4096).suffix(" px"));
            commit |= settled(&r);
            ui.label("×");
            let r = ui.add(egui::DragValue::new(&mut draft.height).range(64..=4096).suffix(" px"));
            commit |= settled(&r);
        });
        ui.weak(format!("In the run's folder: pictures/{}/<step>.png", fluidcraft_api::hardcopy::folder(scene)));
    }
    let new = on.then_some(draft);
    if new == now {
        ui.data_mut(|d| d.remove::<Hardcopy>(id));
        return None;
    }
    if commit || !on {
        ui.data_mut(|d| d.remove::<Hardcopy>(id));
        return Some(new);
    }
    // a number still being dragged or typed: kept here until it is let go
    ui.data_mut(|d| d.insert_temp(id, draft));
    None
}

/// Whether a number is let go of: a drag ended, its box was left, or it changed otherwise (the
/// arrow keys).
fn settled(r: &egui::Response) -> bool {
    r.drag_stopped() || r.lost_focus() || (r.changed() && !r.dragged() && !r.has_focus())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_narrow_panel_shows_the_whole_of_every_row() {
        for unit in [PictureUnit::Steps, PictureUnit::SimSeconds] {
            for now in [None, Some(Hardcopy { unit, ..Hardcopy::default() })] {
                let past = crate::app::past_the_edge(|panel| assert_eq!(ui(panel, "Velocity on the part, Z section", now), None, "drawing changed nothing"));
                assert!(past.is_empty(), "{now:?}: {past:#?}");
            }
        }
    }
}
