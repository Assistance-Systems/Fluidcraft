// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of evaporation and condensation at a free surface (the Lee model), in the heat
//! panel of a free-surface physics: on or off, the saturation temperature, the latent heat and
//! the two coefficients (automatic values with their reasons, `value.set` with units), the
//! reference (operating) pressure, and how the saturation temperature follows the pressure
//! (constant, or Clausius–Clapeyron with the vapour's gas constant; a table is set in the case
//! file or through the commands). Each change of the panel's own rows is an `evaporation.set`.

use super::{text, Panel};
use eframe::egui;
use fluidcraft_case::evaporation::{Evaporation, SaturationLaw, WATER_GAS_CONSTANT};
use fluidcraft_case::setup::Continuum;
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// J/(kg K).
const GAS_CONSTANT: Dim = Dim::SPECIFIC_HEAT;

/// Whether `key` of a physics' panel belongs to the evaporation rows.
pub(super) fn is_key(key: &str) -> bool {
    key == "evaporation" || key.starts_with("evaporation.")
}

/// The command for a change of the evaporation rows of physics `c`: `evaporation` (on/off),
/// `evaporation.reference_pressure` (Pa), `evaporation.saturation_law` (constant or
/// clausius_clapeyron) and `evaporation.gas_constant` (J/(kg K), of Clausius–Clapeyron).
pub(super) fn edit(c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    if key == "evaporation" {
        let e = new.as_bool()?.then(Evaporation::default);
        return Some(("evaporation.set", json!({"physics": physics, "evaporation": e})));
    }
    let mut e = c.evaporation.clone()?;
    match key.strip_prefix("evaporation.")? {
        "reference_pressure" => e.reference_pressure = new.as_f64()?,
        "saturation_law" => {
            e.saturation_law = match new.as_str()? {
                "constant" => SaturationLaw::Constant,
                "clausius_clapeyron" => SaturationLaw::ClausiusClapeyron { gas_constant: WATER_GAS_CONSTANT },
                _ => return None,
            }
        }
        "gas_constant" => e.saturation_law = SaturationLaw::ClausiusClapeyron { gas_constant: new.as_f64()? },
        _ => return None,
    }
    Some(("evaporation.set", json!({"physics": physics, "evaporation": e})))
}

/// The saturation law as the drop-down names it.
fn law_id(l: &SaturationLaw) -> &'static str {
    match l {
        SaturationLaw::Constant => "constant",
        SaturationLaw::ClausiusClapeyron { .. } => "clausius_clapeyron",
        SaturationLaw::Table { .. } => "table",
    }
}

impl Panel<'_> {
    /// Evaporation and condensation of free-surface physics `c` with heat on.
    pub(super) fn evaporation(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let why_not = if c.evaporation.is_some() {
            None
        } else if c.multiphase.is_some() {
            Some("evaporation works on one liquid under its own vapour: switch more fluids off first")
        } else if c.cavitation.is_some() {
            Some("evaporation does not go with cavitation: switch cavitation off first")
        } else {
            None
        };
        self.check(ui, "evaporation", "Evaporation and condensation", c.evaporation.is_some(), why_not);
        let Some(e) = &c.evaporation else { return };
        let node = fluidcraft_case::NodePath::new(&["physics", &c.name, "evaporation"]).0;
        self.values(ui, &node, Some(&["saturation_temperature", "latent_heat", "evaporation_coefficient", "condensation_coefficient"]));
        self.num(ui, "evaporation.reference_pressure", "Operating pressure", e.reference_pressure, "Pa", Dim::PRESSURE);
        let mut laws =
            vec![("constant".to_string(), "Constant".to_string(), None), ("clausius_clapeyron".to_string(), "Follows the pressure (Clausius–Clapeyron)".to_string(), None)];
        if let SaturationLaw::Table { points } = &e.saturation_law {
            laws.push(("table".to_string(), format!("Table of {} points", points.len()), Some("set in the case file or with evaporation.set".to_string())));
        }
        self.pick(ui, "evaporation.saturation_law", "Saturation law", law_id(&e.saturation_law), &laws);
        if let SaturationLaw::ClausiusClapeyron { gas_constant } = e.saturation_law {
            self.num(ui, "evaporation.gas_constant", "   Vapour gas constant R/M", gas_constant, "J/(kg K)", GAS_CONSTANT);
        }
        text(ui, "Wall boiling", "not modelled: walls heat the liquid by conduction".to_string());
    }
}

#[cfg(test)]
mod tests {
    use crate::setupprops::{edit_for, show};
    use crate::setuptree::{Model, SetupNode};
    use eframe::egui;
    use fluidcraft_case::evaporation::SaturationLaw;
    use serde_json::json;

    /// The text egui painted.
    fn painted(shapes: &[egui::epaint::ClippedShape]) -> Vec<String> {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let mut out = vec![];
        shapes.iter().for_each(|c| walk(&c.shape, &mut out));
        out
    }

    #[test]
    fn heat_and_evaporation_of_a_free_surface_are_rows_the_api_takes() {
        let mut session = fluidcraft_api::Session::default();
        let t: fluidcraft::model::TemplateInputs = serde_json::from_value(json!({"template": "wind_tunnel", "speed": 0.5})).unwrap();
        session.case = fluidcraft::case::Case::from_template(&t);
        let p = session.case.setup.physics.get(0).unwrap().name.clone();
        let phases = json!({"type": "free_surface", "liquid": "Water", "gas": "Air"});
        let fs = json!({"name": p, "time": "transient", "turbulence": "laminar", "phases": phases, "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.0}});
        fluidcraft_api::execute(&mut session, "physics.set", fs).unwrap();
        let heat = SetupNode::Model(p.clone(), Model::Heat);
        let steps = [
            ("energy", json!(true)),
            ("evaporation", json!(true)),
            ("evaporation.reference_pressure", json!(2e5)),
            ("evaporation.saturation_law", json!("clausius_clapeyron")),
            ("evaporation.gas_constant", json!(462.0)),
            ("evaporation.saturation_law", json!("constant")),
        ];
        for (k, v) in steps {
            let before = session.case.setup.clone();
            let (id, params) = edit_for(&session.case.setup, &heat, k, v.clone()).unwrap_or_else(|| panic!("no edit for {k}"));
            fluidcraft_api::execute(&mut session, id, params.clone()).unwrap_or_else(|e| panic!("{k} = {v}: {id} {params}: {}", e.message));
            assert_ne!(session.case.setup, before, "{k} = {v} changed nothing");
            let c = session.case.setup.physics.by_name(&p).unwrap();
            match k {
                "energy" => assert!(c.energy.is_some() && c.evaporation.is_none()),
                "evaporation" => assert!(c.evaporation.as_ref().unwrap().evaporation_coefficient.is_auto()),
                "evaporation.reference_pressure" => assert_eq!(c.evaporation.as_ref().unwrap().reference_pressure, 2e5),
                "evaporation.gas_constant" => assert_eq!(c.evaporation.as_ref().unwrap().saturation_law, SaturationLaw::ClausiusClapeyron { gas_constant: 462.0 }),
                _ => assert_eq!(Some(super::law_id(&c.evaporation.as_ref().unwrap().saturation_law)), v.as_str()),
            }
        }
        // the gas constant is a row of Clausius–Clapeyron only
        assert!(edit_for(&session.case.setup, &heat, "evaporation.saturation_law", json!("table")).is_none());
        // the panel draws the rows without asking for anything
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        let mut text = vec![];
        for _ in 0..2 {
            let mut asked = None;
            let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &session.case, None, &heat)));
            text = painted(&std::mem::take(&mut out.shapes));
            out.drop_without_applying_deltas();
            let asked = asked.unwrap();
            assert!(asked.commands.is_empty() && asked.errors.is_empty(), "drawing asked for something");
        }
        assert!(!text.iter().any(|t| t.contains("widget ID")), "two widgets share an id: {text:?}");
        for w in ["Evaporation and condensation", "Operating pressure", "Saturation law", "Wall boiling"] {
            assert!(text.iter().any(|t| t.contains(w)), "{w} not drawn: {text:?}");
        }
        // off again: the physics keeps its heat
        let (id, params) = edit_for(&session.case.setup, &heat, "evaporation", json!(false)).unwrap();
        fluidcraft_api::execute(&mut session, id, params).unwrap();
        let c = session.case.setup.physics.by_name(&p).unwrap();
        assert!(c.evaporation.is_none() && c.energy.is_some());
    }
}
