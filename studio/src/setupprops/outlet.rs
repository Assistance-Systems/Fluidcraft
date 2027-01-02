// SPDX-License-Identifier: AGPL-3.0-or-later
//! The outlet rows of the boundary panel: what a pressure outlet does with backflow (a combo
//! with help on when to use it) and the optional target mass flow, every change a
//! `boundary.backflow` or `boundary.target_mass_flow` command. A flow-split outlet's split is a
//! setting of its kind (`boundary.set`), shown with the other kind settings. The labels are
//! glossary terms: their tooltips carry the STAR-CCM+ and Fluent names.

use super::Panel;
use eframe::egui;
use fluidcraft_case::outlet::Backflow;
use fluidcraft_case::setup::{Boundary, BoundaryKind};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// The command for a change of an outlet row: `backflow` ("normal" or "prevent") and
/// `target_mass_flow` (kg/s; null or 0: no target).
pub(super) fn boundary_edit(region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    match key {
        "backflow" => Some(("boundary.backflow", json!({"region": region, "name": name, "backflow": new.as_str()?}))),
        "target_mass_flow" => {
            let m = new.as_f64().filter(|v| *v > 0.0);
            Some(("boundary.target_mass_flow", json!({"region": region, "name": name, "target_mass_flow": m})))
        }
        _ => None,
    }
}

/// What the drop-down says about each choice, for the hover of its row.
pub(super) fn backflow_help(b: Backflow) -> &'static str {
    match b {
        Backflow::Normal => "Flow that comes back in is let in: the plain pressure outlet. In a flow of one fluid it comes from still surroundings at the pressure above, straight in, at the speed that pressure drives.",
        Backflow::Prevent => "Faces where the flow would come in are closed: walls that it slides along until the pressure inside is higher than the outlet's. Use it when a wake or recirculation reaches the outlet (a short tunnel, a hull near the end) and the run struggles; better still, move the outlet away.",
    }
}

impl Panel<'_> {
    /// A pressure outlet's backflow and target mass flow.
    pub(super) fn outlet_rows(&mut self, ui: &mut egui::Ui, b: &Boundary) {
        if !matches!(b.kind, BoundaryKind::Outlet { .. }) && b.backflow.is_default() && b.target_mass_flow.is_none() {
            return;
        }
        let options: Vec<(String, String, Option<String>)> = Backflow::ALL.iter().map(|x| (x.id().to_string(), x.label().to_string(), None)).collect();
        crate::app::field(ui, "Backflow");
        if let Some(v) = self.combo(ui, "backflow", b.backflow.id(), &options, 170.0) {
            self.change("backflow", json!(v));
        }
        ui.end_row();
        crate::app::field(ui, "Target mass flow");
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, "target_mass_flow", "Target mass flow", b.target_mass_flow, "kg/s", Dim::MASS_FLOW, 90.0, "the pressure decides") {
                self.change("target_mass_flow", json!(v));
            }
            if b.target_mass_flow.is_some() && ui.small_button("No target").on_hover_text("The pressure above decides the flow again").clicked() {
                self.change("target_mass_flow", Value::Null);
            }
        });
        ui.end_row();
        ui.label("");
        ui.weak(backflow_help(b.backflow));
        ui.end_row();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_rows_make_the_outlet_commands() {
        let (id, p) = boundary_edit("Tunnel", "Outlet", "backflow", json!("prevent")).unwrap();
        assert_eq!((id, p["backflow"].clone()), ("boundary.backflow", json!("prevent")));
        let (id, p) = boundary_edit("Tunnel", "Outlet", "target_mass_flow", json!(2.5)).unwrap();
        assert_eq!((id, p["target_mass_flow"].clone()), ("boundary.target_mass_flow", json!(2.5)));
        // an emptied box, or 0, takes the target off
        let (_, p) = boundary_edit("Tunnel", "Outlet", "target_mass_flow", Value::Null).unwrap();
        assert!(p["target_mass_flow"].is_null());
        assert!(boundary_edit("Tunnel", "Outlet", "pressure", json!(1.0)).is_none());
        // no word in the help points a direction by words the style forbids
        for b in Backflow::ALL {
            let t = format!("{} {}", b.label(), backflow_help(b)).to_lowercase();
            assert!(!["upstream", "downstream", " left", " right", " top", " bottom"].iter().any(|w| t.contains(w)), "{t}");
        }
    }
}
