// SPDX-License-Identifier: AGPL-3.0-or-later
//! Melting and solidification on a material's panel (the enthalpy–porosity method): on or off,
//! the solidus and liquidus temperatures, the latent heat, the mushy-zone constant and the
//! solid's own properties (automatic: the liquid's). Each change is a `material.set` of the
//! whole material, as the panel's other rows. The physics' heat shows the material that melts,
//! with a link to it.
//!
//! The labels are the glossary's terms, so each row explains itself with the STAR-CCM+ and
//! Fluent names: Melting-Solidification and Solidification & Melting, Solidus and Liquidus
//! Temperature, Latent Heat of Fusion (Fluent: Melting Heat), Mushy Zone Constant.

use super::{sig6, text, Panel};
use crate::setuptree::SetupNode;
use eframe::egui::{self, RichText};
use fluidcraft_case::phase_change::{PhaseChange, AUTO_MUSHY_CONSTANT};
use fluidcraft_case::setup::{Continuum, Material, Phases};
use fluidcraft_case::units::{range, Dim};
use serde_json::Value;

/// The temperatures it melts between, in °C unless another unit is preferred.
fn between(solidus: f64, liquidus: f64) -> String {
    range(solidus - 273.15, "to", liquidus - 273.15, "°C", sig6)
}

/// The settings of a phase change that the panel changes; the last four are automatic until
/// set (null: automatic again).
const KEYS: [&str; 7] = [
    "solidus",
    "liquidus",
    "latent_heat",
    "mushy_constant",
    "solid_density",
    "solid_conductivity",
    "solid_specific_heat",
];

/// What a material starts with when its phase change is switched on: water freezes at 0 °C
/// with 334 kJ/kg; any other material starts as a pure substance at 300 K with 100 kJ/kg, to
/// be replaced by its own numbers.
pub(super) fn starting(m: &Material) -> PhaseChange {
    if m.name.eq_ignore_ascii_case("water") {
        PhaseChange::pure(273.15, 334_000.0)
    } else {
        PhaseChange::pure(300.0, 100_000.0)
    }
}

/// Set `key` (`phase_change.<x>`) of material `j` (its JSON) to `new`. None when the material
/// does not melt or the key is not a setting of its phase change.
pub(super) fn set(j: &mut Value, key: &str, new: Value) -> Option<()> {
    let k = key.strip_prefix("phase_change.")?;
    if !KEYS.contains(&k) {
        return None;
    }
    j["phase_change"].as_object()?;
    if new.is_null() && KEYS[..3].contains(&k) {
        return None;
    }
    j["phase_change"][k] = new;
    Some(())
}

impl Panel<'_> {
    /// The material's phase change: greyed out until it has heat properties.
    pub(super) fn phase_change(&mut self, ui: &mut egui::Ui, m: &Material) {
        let on = m.phase_change.is_some();
        let why_not = (m.thermal.is_none() && !on)
            .then_some("melting needs the material's heat properties: switch them on first");
        self.check(ui, "phase_change", "Phase change", on, why_not);
        let Some(pc) = m.phase_change else { return };
        self.num(
            ui,
            "phase_change.solidus",
            "Solidus temperature",
            pc.solidus,
            "°C",
            Dim::TEMPERATURE,
        );
        self.num(
            ui,
            "phase_change.liquidus",
            "Liquidus temperature",
            pc.liquidus,
            "°C",
            Dim::TEMPERATURE,
        );
        let (ts, tl) = pc.melting_range();
        let range = if pc.is_pure() {
            format!("{} (a pure substance: 0.01 K, automatic)", between(ts, tl))
        } else {
            between(ts, tl)
        };
        text(ui, "Mushy zone", RichText::new(range).weak());
        self.num(
            ui,
            "phase_change.latent_heat",
            "Latent heat",
            pc.latent_heat,
            "J/kg",
            Dim::NONE,
        );
        self.auto_num(
            ui,
            "phase_change.mushy_constant",
            "Mushy-zone constant",
            pc.mushy_constant,
            AUTO_MUSHY_CONSTANT,
            "kg/(m³·s)",
            Dim::NONE,
        );
        if let Some(th) = m.thermal {
            self.auto_num(
                ui,
                "phase_change.solid_density",
                "Density of the solid",
                pc.solid_density,
                m.density,
                "kg/m³",
                Dim::DENSITY,
            );
            self.auto_num(
                ui,
                "phase_change.solid_specific_heat",
                "Specific heat of the solid",
                pc.solid_specific_heat,
                th.specific_heat,
                "J/(kg·K)",
                Dim::NONE,
            );
            self.auto_num(
                ui,
                "phase_change.solid_conductivity",
                "Conductivity of the solid",
                pc.solid_conductivity,
                th.conductivity,
                "W/(m·K)",
                Dim::NONE,
            );
        }
        match pc.problem() {
            Some(p) => text(ui, "", RichText::new(p).color(crate::preflight::ERR)),
            None => text(ui, "", RichText::new("Melts in transient runs with heat on, in the pressure-based finite-volume solver; the run shows the liquid and solid fractions.").weak()),
        }
    }

    /// On the physics' heat: the material that melts and solidifies, with a link to its
    /// settings.
    pub(super) fn melting(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let Phases::Single { material } = &c.phases else {
            return;
        };
        let Some(m) = self.s.material(material) else {
            return;
        };
        let Some(pc) = m.phase_change else { return };
        let (ts, tl) = pc.melting_range();
        crate::app::field(ui, "Phase change");
        crate::app::in_row(ui, |ui| {
            ui.label(format!(
                "{} melts and solidifies, {}",
                m.name,
                between(ts, tl)
            ));
            if ui
                .small_button("Material")
                .on_hover_text("Its solidus, liquidus, latent heat and mushy-zone constant")
                .clicked()
            {
                self.go(SetupNode::Material(m.name.clone()));
            }
        });
        ui.end_row();
    }
}

#[cfg(test)]
mod tests {
    use super::super::edit_for;
    use crate::setuptree::SetupNode;
    use serde_json::{json, Value};

    #[test]
    fn a_material_melts_from_its_panel() {
        let mut session = fluidcraft_api::Session::default();
        let water = SetupNode::Material("Water".into());
        let steps = [
            ("phase_change", json!(true)),
            ("phase_change.liquidus", json!(274.15)),
            ("phase_change.latent_heat", json!(333_550.0)),
            ("phase_change.mushy_constant", json!(1e5)),
            ("phase_change.mushy_constant", Value::Null),
            ("phase_change.solid_conductivity", json!(2.2)),
            ("phase_change", json!(false)),
        ];
        for (k, v) in steps {
            let before = session.case.setup.clone();
            let (id, p) = edit_for(&session.case.setup, &water, k, v.clone())
                .unwrap_or_else(|| panic!("no edit for {k}"));
            fluidcraft_api::execute(&mut session, id, p.clone())
                .unwrap_or_else(|e| panic!("{k} = {v}: {id} {p}: {}", e.message));
            assert_ne!(session.case.setup, before, "{k} = {v} changed nothing");
            let pc = session.case.setup.material("Water").unwrap().phase_change;
            match k {
                "phase_change" if v == true => assert_eq!(pc.unwrap().solidus, 273.15),
                "phase_change.liquidus" => assert_eq!(pc.unwrap().liquidus, 274.15),
                "phase_change.mushy_constant" => assert_eq!(pc.unwrap().mushy_constant, v.as_f64()),
                "phase_change.solid_conductivity" => {
                    assert_eq!(pc.unwrap().solid_conductivity, Some(2.2))
                }
                "phase_change" => assert!(pc.is_none()),
                _ => {}
            }
        }
        // not a setting of a phase change, nor one that can be automatic, nor one of a material that does not melt
        let on = edit_for(&session.case.setup, &water, "phase_change", json!(true)).unwrap();
        fluidcraft_api::execute(&mut session, on.0, on.1).unwrap();
        assert!(edit_for(
            &session.case.setup,
            &water,
            "phase_change.index",
            json!(0.5)
        )
        .is_none());
        assert!(edit_for(
            &session.case.setup,
            &water,
            "phase_change.latent_heat",
            Value::Null
        )
        .is_none());
        assert!(edit_for(
            &session.case.setup,
            &SetupNode::Material("Air".into()),
            "phase_change.solidus",
            json!(1.0)
        )
        .is_none());
        // a liquidus below the solidus is refused by the command
        let (id, p) = edit_for(
            &session.case.setup,
            &water,
            "phase_change.liquidus",
            json!(200.0),
        )
        .unwrap();
        assert!(fluidcraft_api::execute(&mut session, id, p).is_err());
        for l in [
            "Phase change",
            "Solidus temperature",
            "Liquidus temperature",
            "Latent heat",
            "Mushy-zone constant",
            "Mushy zone",
        ] {
            let t = fluidcraft_api::glossary::lookup(l)
                .unwrap_or_else(|| panic!("\"{l}\" has no glossary entry"));
            assert!(!t.star_ccm.is_empty() && !t.fluent.is_empty(), "{l}");
        }
    }
}
