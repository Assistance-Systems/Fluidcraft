// SPDX-License-Identifier: AGPL-3.0-or-later
//! The curvature correction in the physics panel: a tick box under the turbulence model and,
//! while it is on, its strength. Switching it and typing a strength are the
//! `curvature_correction.set` command; Reset hands a typed strength back to FluidCraft
//! (`value.reset`). The labels are glossary terms, so their tooltips carry the STAR-CCM+ and
//! Fluent names ("Curvature Correction", "Curvature Correction Coefficient").

use super::{text, Panel, SET};
use crate::tree::Command;
use eframe::egui::{self, RichText};
use fluidcraft_case::curvature::{applies, CurvatureCorrection};
use fluidcraft_case::setup::Continuum;
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// When to switch it on, in plain words.
const WHEN: &str = "For flow that turns: rotors and impellers, swirl, cyclones, sharp bends and U-bends. SST and Spalart–Allmaras then damp the turbulence where rotation or curvature steadies the flow and raise it where they stir it up, as measured; it costs little.";
/// What it does once on.
const ON: &str = "The production of turbulence is multiplied by a factor from 0 (fully damped) to 1.25, 1 in straight shear flow; the results show it as \"Curvature correction factor\". Strength 1 is the published correction, a smaller one a milder correction.";

/// Why the correction cannot be switched on for physics `c`, if it cannot.
fn why_not(c: &Continuum) -> Option<String> {
    if c.free_surface() {
        Some("the free-surface solver has no curvature correction yet".into())
    } else if c.eulerian.is_some() {
        Some("the two-fluid (Eulerian) solver does not apply it".into())
    } else if !c.equation_of_state.is_constant_density() {
        Some("a run of a compressible gas does not apply it yet".into())
    } else if !applies(c.turbulence) {
        Some(format!(
            "made for k-ω SST and Spalart–Allmaras (also under a DES), not {}",
            c.turbulence.label()
        ))
    } else {
        None
    }
}

impl Panel<'_> {
    /// The curvature correction of physics `c`: shown for the models that take it, and wherever
    /// it is on so that it can be switched off.
    pub(super) fn curvature_correction(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let cc = c.curvature_correction.as_ref();
        if cc.is_none() && !applies(c.turbulence) {
            return;
        }
        let why = why_not(c);
        self.check(
            ui,
            "curvature_correction",
            "Curvature correction",
            cc.is_some(),
            if cc.is_none() { why.as_deref() } else { None },
        );
        let Some(cc) = cc else {
            text(ui, "", RichText::new(WHEN).weak());
            return;
        };
        self.strength(ui, c, cc);
        text(
            ui,
            "",
            RichText::new(why.map_or(ON.to_string(), |w| format!("Not applied: {w}."))).weak(),
        );
    }

    /// The strength C_scale, "Auto" while it is the published 1, or "set by you" with a Reset.
    fn strength(&mut self, ui: &mut egui::Ui, c: &Continuum, cc: &CurvatureCorrection) {
        const LABEL: &str = "Curvature correction strength";
        crate::app::field(ui, LABEL);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, "curvature_correction.scale", LABEL, Some(cc.scale.value), "", Dim::NONE, 80.0, "") {
                self.change("curvature_correction.scale", json!(v));
            }
            if cc.scale.is_auto() {
                ui.weak("Auto").on_hover_text("1, the correction as published (Spalart & Shur 1997; Shur et al. 2000; Smirnov & Menter 2009)");
            } else {
                ui.colored_label(SET, "set by you").on_hover_text("Set by you and locked; Reset goes back to the published 1");
                if ui.small_button("Reset").on_hover_text("Hand it back to FluidCraft: the published strength 1").clicked() {
                    let node = format!("physics/{}/curvature_correction", c.name);
                    self.out.commands.push(Command::Exec("value.reset".into(), json!({"node": node, "field": "scale"})));
                }
            }
        });
        ui.end_row();
    }
}

/// The `curvature_correction.set` command for `key` of physics `c`: `curvature_correction`
/// (on or off) or `curvature_correction.scale` (the strength).
pub(super) fn curvature_edit(
    c: &Continuum,
    key: &str,
    new: Value,
) -> Option<(&'static str, Value)> {
    let p = match key {
        "curvature_correction" => json!({"physics": c.name, "on": new.as_bool()?}),
        "curvature_correction.scale" => json!({"physics": c.name, "scale": new.as_f64()?}),
        _ => return None,
    };
    Some(("curvature_correction.set", p))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::setup::{material, templates::wind_tunnel, SetupEdit, Turbulence};

    #[test]
    fn the_box_and_the_strength_are_the_command() {
        let mut s = wind_tunnel("part.stl".into(), 1.0, 10.0, material("Air").unwrap());
        s.physics.0[0].turbulence = Turbulence::KOmegaSst;
        assert_eq!(why_not(&s.physics.0[0]), None);
        for (key, new) in [
            ("curvature_correction", json!(true)),
            ("curvature_correction.scale", json!(0.5)),
        ] {
            let (id, mut p) = curvature_edit(&s.physics.0[0], key, new).unwrap();
            p["command"] = json!(id);
            s.apply(serde_json::from_value::<SetupEdit>(p).unwrap())
                .unwrap();
        }
        let cc = s.physics.0[0].curvature_correction.clone().unwrap();
        assert_eq!((cc.scale(), cc.scale.is_auto()), (0.5, false));
        let (id, mut p) =
            curvature_edit(&s.physics.0[0], "curvature_correction", json!(false)).unwrap();
        p["command"] = json!(id);
        s.apply(serde_json::from_value::<SetupEdit>(p).unwrap())
            .unwrap();
        assert!(s.physics.0[0].curvature_correction.is_none());
        assert!(
            curvature_edit(&s.physics.0[0], "curvature_correction.other", json!(1.0)).is_none()
        );
        s.physics.0[0].turbulence = Turbulence::RealizableKEpsilon;
        assert!(
            why_not(&s.physics.0[0]).unwrap().contains("Realizable k-ε"),
            "{:?}",
            why_not(&s.physics.0[0])
        );
    }
}
