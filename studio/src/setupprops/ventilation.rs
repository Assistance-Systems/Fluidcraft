// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' ventilation and comfort results ("Ventilation and comfort"): the
//! age of air, the gas whose removal is reported, the room air's relative humidity, the
//! occupied zone, and the occupants: their activity and clothing (the presets of ISO 7730 and
//! ASHRAE 55, or values of your own), where their mean radiant temperature comes from and the
//! turbulence intensity of the draught model. Each change is a `ventilation.set`, `comfort.set`
//! or `occupied_zone.set` command.

use super::{text, Panel, SET};
use eframe::egui;
use fluidcraft_case::setup::Continuum;
use fluidcraft_case::units::Dim;
use fluidcraft_case::ventilation::{
    Comfort, OccupiedZone, RadiantTemperature, Ventilation, ACTIVITIES, CLOTHING,
};
use serde_json::{json, Value};

/// Whether `key` of a physics' panel belongs to the ventilation panel.
pub(super) fn is_key(key: &str) -> bool {
    ["ventilation", "comfort", "occupied_zone"]
        .iter()
        .any(|p| key == *p || key.strip_prefix(p).is_some_and(|r| r.starts_with('.')))
}

fn vec3(v: &Value) -> Option<[f64; 3]> {
    serde_json::from_value(v.clone()).ok()
}

/// The command for a change of the ventilation panel of physics `c`: `ventilation` (on/off),
/// `ventilation.age_of_air`, `ventilation.relative_humidity` (a fraction, shown in %),
/// `ventilation.contaminant` (a gas of the mixture, "" for none), `occupied_zone`
/// (whole_region, room, box), `occupied_zone.height`, `.clearance`, `.min`, `.max`, `comfort`
/// (on/off), `comfort.activity` and `comfort.clothing_preset` (a preset's id),
/// `comfort.metabolic_rate`, `comfort.clothing`, `comfort.external_work`, `comfort.radiant`
/// (automatic, air_temperature, fixed), `comfort.radiant.value` (K),
/// `comfort.turbulence_intensity` (a fraction, shown in %) and its `.reset`.
pub(super) fn edit(c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    let vent = c.ventilation.clone().unwrap_or_default();
    let set = |v: Option<Ventilation>| {
        Some((
            "ventilation.set",
            json!({"physics": physics, "ventilation": v}),
        ))
    };
    let zone =
        |z: OccupiedZone| Some(("occupied_zone.set", json!({"physics": physics, "zone": z})));
    match key {
        "ventilation" => return set(new.as_bool()?.then_some(vent)),
        "comfort" => {
            return Some((
                "comfort.set",
                json!({"physics": physics, "comfort": new.as_bool()?.then(Comfort::default)}),
            ))
        }
        "occupied_zone" => {
            return zone(match new.as_str()? {
                "whole_region" => OccupiedZone::WholeRegion,
                "room" => OccupiedZone::room(),
                "box" => OccupiedZone::Box {
                    min: [0.0; 3],
                    max: [1.0, 1.0, OccupiedZone::HEIGHT],
                },
                _ => return None,
            })
        }
        _ => {}
    }
    if let Some(k) = key.strip_prefix("ventilation.") {
        let mut v = vent;
        match k {
            "age_of_air" => v.age_of_air = new.as_bool()?,
            "relative_humidity" => v.relative_humidity = 100.0 * new.as_f64()?,
            "contaminant" => {
                v.contaminant = new.as_str().filter(|g| !g.is_empty()).map(str::to_string)
            }
            _ => return None,
        }
        return set(Some(v));
    }
    if let Some(k) = key.strip_prefix("occupied_zone.") {
        return zone(match (vent.occupied_zone, k) {
            (OccupiedZone::Room { clearance, .. }, "height") => OccupiedZone::Room {
                height: new.as_f64()?,
                clearance,
            },
            (OccupiedZone::Room { height, .. }, "clearance") => OccupiedZone::Room {
                height,
                clearance: new.as_f64()?,
            },
            (OccupiedZone::Box { max, .. }, "min") => OccupiedZone::Box {
                min: vec3(&new)?,
                max,
            },
            (OccupiedZone::Box { min, .. }, "max") => OccupiedZone::Box {
                min,
                max: vec3(&new)?,
            },
            _ => return None,
        });
    }
    let k = key.strip_prefix("comfort.")?;
    let mut cf = vent.comfort.unwrap_or_default();
    match k {
        "activity" => {
            let id = new.as_str()?;
            cf.metabolic_rate = ACTIVITIES.iter().find(|a| a.id == id)?.met;
        }
        "clothing_preset" => {
            let id = new.as_str()?;
            cf.clothing = CLOTHING.iter().find(|x| x.id == id)?.clo;
        }
        "metabolic_rate" => cf.metabolic_rate = new.as_f64()?,
        "clothing" => cf.clothing = new.as_f64()?,
        "external_work" => cf.external_work = new.as_f64()?,
        "radiant" => {
            cf.radiant_temperature = match new.as_str()? {
                "automatic" => RadiantTemperature::Automatic,
                "air_temperature" => RadiantTemperature::AirTemperature,
                // the room's starting temperature to begin with
                "fixed" => RadiantTemperature::Fixed {
                    value: c.energy.as_ref().map_or(293.15, |e| e.initial_temperature),
                },
                _ => return None,
            }
        }
        "radiant.value" => {
            cf.radiant_temperature = RadiantTemperature::Fixed {
                value: new.as_f64()?,
            }
        }
        "turbulence_intensity" => cf.turbulence_intensity = Some(100.0 * new.as_f64()?),
        "turbulence_intensity.reset" => cf.turbulence_intensity = None,
        _ => return None,
    }
    Some(("comfort.set", json!({"physics": physics, "comfort": cf})))
}

fn options(v: &[(&str, String)]) -> Vec<(String, String, Option<String>)> {
    v.iter()
        .map(|(id, l)| (id.to_string(), l.clone(), None))
        .collect()
}

impl Panel<'_> {
    /// The ventilation and comfort results of physics `c`.
    pub(super) fn ventilation(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let on = c.ventilation.is_some();
        let why = (c.free_surface() && !on).then_some(
            "ventilation and comfort results are for one fluid: a free surface has none",
        );
        self.check(ui, "ventilation", "Ventilation and comfort", on, why);
        let Some(v) = &c.ventilation else { return };
        self.check(
            ui,
            "ventilation.age_of_air",
            "   Age of air",
            v.age_of_air,
            None,
        );
        let mut gases = vec![(String::new(), "none".to_string(), None)];
        if let Some(sp) = &c.species {
            gases.extend(
                sp.components
                    .iter()
                    .map(|x| (x.gas.clone(), x.label(), None)),
            );
        }
        let named = v.contaminant.clone().unwrap_or_default();
        let shown = c
            .species
            .as_ref()
            .and_then(|sp| sp.component(&named))
            .map_or(named, |x| x.gas.clone());
        self.pick(
            ui,
            "ventilation.contaminant",
            "   Contaminant gas",
            &shown,
            &gases,
        );
        self.num(
            ui,
            "ventilation.relative_humidity",
            "   Relative humidity",
            v.relative_humidity / 100.0,
            "%",
            Dim::NONE,
        );
        // where the occupants are
        let no_floor = c.gravity.is_none().then(|| "a room's occupied zone starts at the floor, which gravity points to: switch gravity on".to_string());
        let zones = vec![
            ("whole_region".to_string(), "Whole region".to_string(), None),
            (
                "room".to_string(),
                "Lower part of the room".to_string(),
                no_floor,
            ),
            ("box".to_string(), "A box".to_string(), None),
        ];
        let id = match v.occupied_zone {
            OccupiedZone::WholeRegion => "whole_region",
            OccupiedZone::Room { .. } => "room",
            OccupiedZone::Box { .. } => "box",
        };
        self.pick(ui, "occupied_zone", "   Occupied zone", id, &zones);
        match v.occupied_zone {
            OccupiedZone::WholeRegion => {}
            OccupiedZone::Room { height, clearance } => {
                self.num(
                    ui,
                    "occupied_zone.height",
                    "      Occupied zone height",
                    height,
                    "m",
                    Dim::LENGTH,
                );
                self.num(
                    ui,
                    "occupied_zone.clearance",
                    "      Clearance from the walls",
                    clearance,
                    "m",
                    Dim::LENGTH,
                );
            }
            OccupiedZone::Box { min, max } => {
                self.vec3(
                    ui,
                    "occupied_zone.min",
                    "      From corner",
                    min,
                    "m",
                    Dim::LENGTH,
                );
                self.vec3(
                    ui,
                    "occupied_zone.max",
                    "      To corner",
                    max,
                    "m",
                    Dim::LENGTH,
                );
            }
        }
        // the occupants
        let has = v.comfort.is_some();
        let no_heat = (c.energy.is_none() && !has).then_some(
            "thermal comfort needs the air temperature: switch heat on (Heat and scalars)",
        );
        self.check(ui, "comfort", "   Thermal comfort", has, no_heat);
        if let Some(cf) = &v.comfort {
            self.comfort(ui, cf);
        }
        let fields: Vec<&str> = fluidcraft_api::ventilation::planned_fields(c)
            .into_iter()
            .map(|(n, _, _)| n)
            .collect();
        let fields = if fields.is_empty() {
            "none yet (they need the finite-volume method, and heat for comfort and humidity)"
                .to_string()
        } else {
            fields.join(", ")
        };
        text(ui, "   Fields", egui::RichText::new(fields).weak());
    }

    /// The occupants: activity, clothing, mean radiant temperature and draught.
    fn comfort(&mut self, ui: &mut egui::Ui, cf: &Comfort) {
        let own = (
            "custom".to_string(),
            "Your own value".to_string(),
            Some("type it in the row below".to_string()),
        );
        let mut acts = options(&ACTIVITIES.map(|a| (a.id, format!("{} ({} met)", a.label, a.met))));
        acts.push(own.clone());
        self.pick(
            ui,
            "comfort.activity",
            "      Activity",
            cf.activity().map_or("custom", |a| a.id),
            &acts,
        );
        self.num(
            ui,
            "comfort.metabolic_rate",
            "      Metabolic rate",
            cf.metabolic_rate,
            "met",
            Dim::NONE,
        );
        let mut clothes =
            options(&CLOTHING.map(|x| (x.id, format!("{} ({} clo)", x.label, x.clo))));
        clothes.push(own);
        self.pick(
            ui,
            "comfort.clothing_preset",
            "      Clothing",
            cf.clothing_preset().map_or("custom", |x| x.id),
            &clothes,
        );
        self.num(
            ui,
            "comfort.clothing",
            "      Clothing insulation",
            cf.clothing,
            "clo",
            Dim::NONE,
        );
        self.num(
            ui,
            "comfort.external_work",
            "      External work",
            cf.external_work,
            "met",
            Dim::NONE,
        );
        let radiant = vec![
            (
                "automatic".to_string(),
                RadiantTemperature::Automatic.label(),
                None,
            ),
            (
                "air_temperature".to_string(),
                RadiantTemperature::AirTemperature.label(),
                None,
            ),
            (
                "fixed".to_string(),
                "one value everywhere".to_string(),
                None,
            ),
        ];
        let id = match cf.radiant_temperature {
            RadiantTemperature::Automatic => "automatic",
            RadiantTemperature::AirTemperature => "air_temperature",
            RadiantTemperature::Fixed { .. } => "fixed",
        };
        self.pick(
            ui,
            "comfort.radiant",
            "      Radiant temperature from",
            id,
            &radiant,
        );
        if let RadiantTemperature::Fixed { value } = cf.radiant_temperature {
            self.num(
                ui,
                "comfort.radiant.value",
                "         Mean radiant temperature",
                value,
                "°C",
                Dim::TEMPERATURE,
            );
        }
        let label = "      Turbulence intensity for draught";
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            let hint = "from the turbulence (40 % without)";
            if let Some(x) = self.num_box(
                ui,
                "comfort.turbulence_intensity",
                label,
                cf.turbulence_intensity.map(|t| t / 100.0),
                "%",
                Dim::NONE,
                90.0,
                hint,
            ) {
                self.change("comfort.turbulence_intensity", json!(x));
            }
            ui.weak("%");
            if cf.turbulence_intensity.is_some() {
                ui.colored_label(SET, "set by you");
                if ui
                    .small_button("Reset")
                    .on_hover_text(
                        "From the turbulence model's k again (40 % without one, as ISO 7730 takes)",
                    )
                    .clicked()
                {
                    self.change("comfort.turbulence_intensity.reset", Value::Null);
                }
            }
        });
        ui.end_row();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setupprops::{edit_for, show};
    use crate::setuptree::{Model, SetupNode};

    /// A wind tunnel on the finite-volume method, with heat.
    fn session() -> fluidcraft_api::Session {
        let mut session = fluidcraft_api::Session::default();
        let t: fluidcraft::model::TemplateInputs =
            serde_json::from_value(json!({"template": "wind_tunnel", "speed": 2.0})).unwrap();
        session.case = fluidcraft::case::Case::from_template(&t);
        let p = physics(&session);
        fluidcraft_api::execute(
            &mut session,
            "energy.set",
            json!({"physics": p, "energy": {"initial_temperature": 293.15}}),
        )
        .unwrap();
        session
    }

    fn physics(session: &fluidcraft_api::Session) -> String {
        session.case.setup.physics.get(0).unwrap().name.clone()
    }

    #[test]
    fn ventilation_settings_are_commands_the_api_takes() {
        let mut session = session();
        let p = physics(&session);
        let node = SetupNode::Model(p.clone(), Model::Ventilation);
        let steps: Vec<(&str, Value)> = vec![
            ("ventilation", json!(true)),
            ("ventilation.relative_humidity", json!(0.4)),
            ("comfort", json!(true)),
            ("comfort.activity", json!("standing_light")),
            ("comfort.clothing_preset", json!("summer")),
            ("comfort.metabolic_rate", json!(1.4)),
            ("comfort.clothing", json!(0.7)),
            ("comfort.external_work", json!(0.1)),
            ("comfort.radiant", json!("fixed")),
            ("comfort.radiant.value", json!(297.15)),
            ("comfort.turbulence_intensity", json!(0.3)),
            ("comfort.turbulence_intensity.reset", Value::Null),
            ("occupied_zone", json!("box")),
            ("occupied_zone.max", json!([2.0, 2.0, 1.1])),
            ("occupied_zone", json!("whole_region")),
            ("ventilation.age_of_air", json!(false)),
            ("comfort", json!(false)),
            ("ventilation", json!(false)),
        ];
        for (key, v) in steps {
            let before = session.case.setup.clone();
            let (id, params) = edit_for(&session.case.setup, &node, key, v.clone())
                .unwrap_or_else(|| panic!("no setting {key}"));
            fluidcraft_api::execute(&mut session, id, params.clone())
                .unwrap_or_else(|e| panic!("{key} = {v}: {id} {params}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
            let c = session.case.setup.physics.by_name(&p).unwrap();
            let cf = c.ventilation.as_ref().and_then(|x| x.comfort.clone());
            match key {
                "ventilation.relative_humidity" => {
                    assert_eq!(c.ventilation.as_ref().unwrap().relative_humidity, 40.0)
                }
                "comfort.activity" => assert_eq!(cf.unwrap().metabolic_rate, 1.6),
                "comfort.clothing_preset" => assert_eq!(cf.unwrap().clothing, 0.5),
                "comfort.radiant" => assert_eq!(
                    cf.unwrap().radiant_temperature,
                    RadiantTemperature::Fixed { value: 293.15 }
                ),
                "comfort.turbulence_intensity" => {
                    assert_eq!(cf.unwrap().turbulence_intensity, Some(30.0))
                }
                "occupied_zone.max" => assert_eq!(
                    c.ventilation.as_ref().unwrap().occupied_zone,
                    OccupiedZone::Box {
                        min: [0.0; 3],
                        max: [2.0, 2.0, 1.1]
                    }
                ),
                _ => {}
            }
        }
        assert!(session
            .case
            .setup
            .physics
            .by_name(&p)
            .unwrap()
            .ventilation
            .is_none());
        // only a room's zone has a height
        assert!(edit_for(
            &session.case.setup,
            &node,
            "occupied_zone.height",
            json!(1.1)
        )
        .is_none());
    }

    #[test]
    fn the_ventilation_panel_draws_each_value_once() {
        let mut session = session();
        let p = physics(&session);
        for (id, params) in [
            (
                "physics.set",
                json!({"name": p, "gravity": [0.0, 0.0, -9.81]}),
            ),
            (
                "comfort.set",
                json!({"physics": p, "comfort": {"radiant_temperature": {"type": "fixed", "value": 296.0}, "turbulence_intensity": 20.0}}),
            ),
            (
                "occupied_zone.set",
                json!({"physics": p, "zone": {"type": "room", "height": 1.1, "clearance": 0.5}}),
            ),
        ] {
            fluidcraft_api::execute(&mut session, id, params).unwrap();
        }
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(340.0, 3000.0),
            )),
            ..Default::default()
        };
        for n in [
            SetupNode::Model(p.clone(), Model::Ventilation),
            SetupNode::Physics(p.clone()),
        ] {
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| {
                    asked = Some(show(ui, &session.case, None, &n))
                });
                let shapes = std::mem::take(&mut out.shapes);
                out.drop_without_applying_deltas();
                let clash = shapes.iter().any(|c| match &c.shape {
                    egui::Shape::Text(t) => t.galley.text().contains("widget ID"),
                    egui::Shape::Vec(v) => v.iter().any(|s| matches!(s, egui::Shape::Text(t) if t.galley.text().contains("widget ID"))),
                    _ => false,
                });
                assert!(!clash, "{}: two widgets share an id", n.path());
                let asked = asked.unwrap();
                assert!(
                    asked.commands.is_empty() && asked.errors.is_empty(),
                    "{}: drawing asked for something",
                    n.path()
                );
            }
        }
    }

    #[test]
    fn ventilation_labels_have_glossary_entries() {
        let labels = [
            "Ventilation and comfort",
            "Age of air",
            "Contaminant gas",
            "Relative humidity",
            "Occupied zone",
            "Occupied zone height",
            "Clearance from the walls",
            "Thermal comfort",
            "Activity",
            "Metabolic rate",
            "Clothing",
            "Clothing insulation",
            "External work",
            "Radiant temperature from",
            "Mean radiant temperature",
            "Turbulence intensity for draught",
        ];
        for l in labels {
            assert!(
                fluidcraft_api::glossary::lookup(l).is_some(),
                "\"{l}\" has no glossary entry"
            );
        }
        assert_eq!(Model::Ventilation.label(), "Ventilation and comfort");
        assert!(fluidcraft_api::glossary::lookup(Model::Ventilation.label()).is_some());
    }
}
