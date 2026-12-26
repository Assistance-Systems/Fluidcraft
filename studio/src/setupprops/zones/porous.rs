// SPDX-License-Identifier: AGPL-3.0-or-later
//! Settings of porous zones and nets that the generic zone panel cannot show: where a porous
//! medium's resistances come from (typed, measured pressure drops, a packed bed) and what they
//! work out to in the region's fluid; a net's solidity (automatic from the twines, or set), its
//! screen model, its layer and the twine Reynolds number.

use super::super::{text, Panel};
use eframe::egui;
use fluidcraft_case::porous::{twine_reynolds, ScreenModel, TWINE_RE_RANGE};
use fluidcraft_case::setup::{BoundaryKind, Phases, ZoneShape};
use fluidcraft_case::units::Dim;
use fluidcraft_case::zones::{PhysicsZone, PorousFit, ZoneModel};
use serde_json::{json, Value};

/// The model settings shown here instead of by the generic panel.
pub const OWN_KEYS: [&str; 4] = ["fit", "screen", "solidity", "thickness"];

fn screens() -> Vec<(String, String, Option<String>)> {
    [ScreenModel::Loland, ScreenModel::KristiansenFaltinsen]
        .map(|m| (serde_json::to_value(m).ok().and_then(|v| v.as_str().map(String::from)).unwrap_or_default(), m.label().to_string(), None))
        .to_vec()
}

fn sources() -> Vec<(String, String, Option<String>)> {
    [("none", "Coefficients as typed"), ("measured", "Measured pressure drops"), ("packed_bed", "Packed bed of spheres (Ergun)")]
        .map(|(v, l)| (v.to_string(), l.to_string(), None))
        .to_vec()
}

/// `x` in a short form for read-only rows.
fn short(x: f64) -> String {
    if x != 0.0 && (x.abs() >= 1e5 || x.abs() < 1e-2) {
        format!("{x:.3e}")
    } else {
        format!("{}", (x * 1e4).round() / 1e4)
    }
}

impl Panel<'_> {
    /// The fluid (kinematic viscosity m²/s, density kg/m³) and the fastest inlet speed (m/s) of
    /// region `region`.
    fn zone_fluid(&self, region: &str) -> Option<(f64, f64, f64)> {
        let r = self.s.regions.by_name(region)?;
        let p = self.s.physics.by_name(&r.physics)?;
        let mat = match &p.phases {
            Phases::Single { material } => self.s.material(material)?,
            Phases::FreeSurface { liquid, .. } => self.s.material(liquid)?,
        };
        let speed = r
            .boundaries
            .iter()
            .filter_map(|b| match b.kind {
                BoundaryKind::Inlet { speed, .. } => Some(speed.abs()),
                _ => None,
            })
            .fold(0.0, f64::max);
        Some((mat.nu(), mat.density, speed))
    }

    /// The rows of a porous zone's or a net's own settings, under the generic ones.
    pub(super) fn porous_rows(&mut self, ui: &mut egui::Ui, region: &str, z: &PhysicsZone) {
        let fluid = self.zone_fluid(region);
        match &z.model {
            ZoneModel::Porous(p) => {
                let from = match &p.fit {
                    None => "none",
                    Some(PorousFit::Measured { .. }) => "measured",
                    Some(PorousFit::PackedBed { .. }) => "packed_bed",
                };
                self.pick(ui, "model.fit.from", "Resistance from", from, &sources());
                match &p.fit {
                    Some(PorousFit::PackedBed { diameter }) => self.num(ui, "model.fit.diameter", "Particle diameter", *diameter, "m", Dim::LENGTH),
                    Some(PorousFit::Measured { points, thickness, transverse }) => {
                        for (i, pt) in points.iter().enumerate() {
                            crate::app::field(ui, &format!("Measured point {}", i + 1));
                            crate::app::in_row(ui, |ui| {
                                if let Some(v) = self.num_box(ui, &format!("model.fit.points.{i}.0"), "velocity", Some(pt[0]), "m/s", Dim::NONE, 60.0, "") {
                                    self.change(&format!("model.fit.points.{i}.0"), json!(v));
                                }
                                ui.weak("m/s");
                                if let Some(v) = self.num_box(ui, &format!("model.fit.points.{i}.1"), "pressure drop", Some(pt[1]), "Pa", Dim::NONE, 60.0, "") {
                                    self.change(&format!("model.fit.points.{i}.1"), json!(v));
                                }
                                ui.weak("Pa");
                                if points.len() > 1 && ui.small_button("✕").on_hover_text("Remove this point").clicked() {
                                    self.change(&format!("model.fit.points.remove.{i}"), Value::Null);
                                }
                            });
                            ui.end_row();
                        }
                        crate::app::field(ui, "");
                        if ui.button("Add a point").clicked() {
                            self.change("model.fit.points.add", Value::Null);
                        }
                        ui.end_row();
                        self.num(ui, "model.fit.thickness", "Sample thickness", *thickness, "m", Dim::LENGTH);
                        self.num(ui, "model.fit.transverse", "Transverse resistance factor", *transverse, "", Dim::NONE);
                    }
                    None => {}
                }
                if let Some((nu, rho, _)) = fluid {
                    match p.resistance(nu, rho) {
                        Ok(r) if p.fit.is_some() => {
                            text(ui, "Viscous resistance used", format!("{} 1/m²", r.viscous.map(short).join(", ")));
                            text(ui, "Inertial resistance used", format!("{} 1/m", r.inertial.map(short).join(", ")));
                            text(ui, "", egui::RichText::new(r.why).weak());
                        }
                        Ok(_) => {}
                        Err(e) => text(ui, "", egui::RichText::new(e).color(crate::preflight::ERR)),
                    }
                }
            }
            ZoneModel::Net(n) => {
                let sn = n.solidity_resolved();
                crate::app::field(ui, "Net solidity");
                crate::app::in_row(ui, |ui| {
                    if let Some(v) = self.num_box(ui, "model.solidity", "net solidity", Some(sn.value), "", Dim::NONE, 70.0, "") {
                        self.change("model.solidity", json!(v));
                    }
                    if sn.is_auto() {
                        ui.weak("automatic").on_hover_text(sn.explain("Sn"));
                    } else if ui.small_button("Automatic").on_hover_text("Work the solidity out from the twine diameter and the mesh bar length").clicked() {
                        self.change("model.solidity", Value::Null);
                    }
                });
                ui.end_row();
                let screen = serde_json::to_value(n.screen).ok().and_then(|v| v.as_str().map(String::from)).unwrap_or_default();
                self.pick(ui, "model.screen", "Screen model", &screen, &screens());
                if matches!(z.shape, ZoneShape::Cylinder { .. }) {
                    crate::app::field(ui, "Net layer thickness");
                    crate::app::in_row(ui, |ui| {
                        if let Some(v) = self.num_box(ui, "model.thickness", "net layer thickness", n.thickness, "m", Dim::LENGTH, 70.0, "3 cells") {
                            self.change("model.thickness", json!(v));
                        }
                        if n.thickness.is_none() {
                            ui.weak("automatic: three cells of the mesh at the net");
                        } else if ui.small_button("Automatic").clicked() {
                            self.change("model.thickness", Value::Null);
                        }
                    });
                    ui.end_row();
                } else {
                    text(ui, "Net layer", "the box, across its thinnest side");
                }
                if let Some((nu, _, speed)) = fluid.filter(|f| f.2 > 0.0) {
                    let re = twine_reynolds(speed, n.twine_diameter, nu, n.sn());
                    let mut t = egui::RichText::new(format!("{:.0} at the inlet speed {speed} m/s", re));
                    if n.screen == ScreenModel::KristiansenFaltinsen && !(TWINE_RE_RANGE.0..=TWINE_RE_RANGE.1).contains(&re) {
                        t = t.color(crate::preflight::ERR);
                    }
                    text(ui, "Twine Reynolds number", t);
                }
            }
            _ => {}
        }
    }
}

/// The zone model `model` (JSON) with setting `key` of this file set to `new`; None for keys
/// this file does not handle.
pub(super) fn model_edit(model: &Value, key: &str, new: &Value) -> Option<Value> {
    let mut m = model.clone();
    let k = key.strip_prefix("model.")?;
    match k {
        "fit.from" => match new.as_str()? {
            "none" => {
                m.as_object_mut()?.remove("fit");
            }
            "measured" => m["fit"] = json!({"from": "measured", "points": [[1.0, 100.0], [2.0, 300.0]], "thickness": 0.1, "transverse": 1.0}),
            "packed_bed" => m["fit"] = json!({"from": "packed_bed", "diameter": 0.005}),
            _ => return None,
        },
        "fit.points.add" => {
            let pts = m["fit"]["points"].as_array_mut()?;
            let last = pts.last().cloned().unwrap_or(json!([1.0, 100.0]));
            pts.push(json!([last[0].as_f64()? * 2.0, last[1].as_f64()? * 3.0]));
        }
        "solidity" | "thickness" | "screen" => {
            if new.is_null() {
                m.as_object_mut()?.remove(k);
            } else {
                m[k] = new.clone();
            }
        }
        _ => {
            if let Some(i) = k.strip_prefix("fit.points.remove.") {
                let i: usize = i.parse().ok()?;
                let pts = m["fit"]["points"].as_array_mut()?;
                (i < pts.len() && pts.len() > 1).then(|| pts.remove(i))?;
            } else if let Some(ij) = k.strip_prefix("fit.points.") {
                let (i, j) = ij.split_once('.')?;
                let (i, j): (usize, usize) = (i.parse().ok()?, j.parse().ok()?);
                m["fit"]["points"].get(i)?.get(j)?;
                m["fit"]["points"][i][j] = new.clone();
            } else if let Some(f) = k.strip_prefix("fit.") {
                m["fit"].get(f)?;
                m["fit"][f] = new.clone();
            } else {
                return None;
            }
        }
    }
    Some(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_new_zone_templates_are_valid_zones() {
        for (label, z) in crate::setuptree::new_zones([1.0, 2.0, 3.0], 2.0) {
            let z: PhysicsZone = serde_json::from_value(z).unwrap_or_else(|e| panic!("{label}: {e}"));
            match label {
                // a fan's curve comes from its data sheet: the new zone asks for it
                "Fan" => assert!(z.problem().is_some_and(|p| p.contains("fan curve")), "{label}: {:?}", z.problem()),
                // and an actuator line's blade from a published rotor or its drawing
                "Actuator line (turning blades)" => assert!(z.problem().is_some_and(|p| p.contains("published rotor")), "{label}: {:?}", z.problem()),
                _ => assert!(z.problem().is_none(), "{label}: {:?}", z.problem()),
            }
        }
    }

    #[test]
    fn porous_and_net_settings_edit_the_model() {
        let p = json!({"type": "porous", "viscous": [0, 0, 0], "inertial": [0, 0, 0]});
        let bed = model_edit(&p, "model.fit.from", &json!("packed_bed")).unwrap();
        assert_eq!(bed["fit"]["from"], "packed_bed");
        let bed = model_edit(&bed, "model.fit.diameter", &json!(0.01)).unwrap();
        assert_eq!(bed["fit"]["diameter"], 0.01);
        let m = model_edit(&bed, "model.fit.from", &json!("measured")).unwrap();
        let m = model_edit(&m, "model.fit.points.1.1", &json!(250.0)).unwrap();
        assert_eq!(m["fit"]["points"][1][1], 250.0);
        let m = model_edit(&m, "model.fit.points.add", &Value::Null).unwrap();
        assert_eq!(m["fit"]["points"].as_array().unwrap().len(), 3);
        let m = model_edit(&m, "model.fit.points.remove.0", &Value::Null).unwrap();
        assert_eq!(m["fit"]["points"][0][1], 250.0);
        assert!(model_edit(&m, "model.fit.points.7.0", &json!(1.0)).is_none());
        let none = model_edit(&m, "model.fit.from", &json!("none")).unwrap();
        assert!(none.get("fit").is_none());
        // a net's solidity: set, then back to automatic
        let n = json!({"type": "net", "twine_diameter": 0.003, "bar_length": 0.025});
        let set = model_edit(&n, "model.solidity", &json!(0.3)).unwrap();
        assert_eq!(set["solidity"], 0.3);
        assert!(model_edit(&set, "model.solidity", &Value::Null).unwrap().get("solidity").is_none());
        assert_eq!(model_edit(&n, "model.screen", &json!("kristiansen_faltinsen")).unwrap()["screen"], "kristiansen_faltinsen");
        assert!(model_edit(&n, "model.twine_diameter", &json!(0.002)).is_none());
        for v in [&bed, &m, &none, &set] {
            serde_json::from_value::<ZoneModel>(v.clone()).unwrap();
        }
    }
}
