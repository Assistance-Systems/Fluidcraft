// SPDX-License-Identifier: AGPL-3.0-or-later
//! Settings of a vegetation zone: what grows there, the density of its leaves and their drag
//! (automatic from the plant, or set), how the leaves are spread over the height, the turbulence
//! the plants make and the heat they take from the air, with the leaf area over the ground and
//! the drag length these come to ([`fluidcraft_case::vegetation`]).

use super::super::{show_in, text, Panel};
use eframe::egui;
use fluidcraft_case::resolved::Resolved;
use fluidcraft_case::units::{written, Dim};
use fluidcraft_case::vegetation::{up, CanopyTurbulence, LeafProfile, Plant};
use fluidcraft_case::zones::{PhysicsZone, ZoneModel};
use serde_json::{json, Value};

/// The unit of a leaf area density.
const DENSITY: &str = "m²/m³";

fn options(all: impl IntoIterator<Item = (&'static str, &'static str)>) -> Vec<(String, String, Option<String>)> {
    all.into_iter().map(|(v, l)| (v.to_string(), l.to_string(), None)).collect()
}

/// `x` to three significant digits, for read-only rows.
fn short(x: f64) -> String {
    let digits = 10f64.powi(2 - x.abs().max(1e-300).log10().floor() as i32);
    show_in((x * digits).round() / digits, "")
}

impl Panel<'_> {
    /// A number that the plant gives until it is set: `now` in key `model.<key>`, with
    /// "Automatic" to hand it back. `name` is what its explanation calls it.
    fn plant_num(&mut self, ui: &mut egui::Ui, key: &str, label: &str, now: &Resolved<f64>, unit: &str, name: &str) {
        let k = format!("model.{key}");
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if now.is_auto() {
                if let Some(v) = self.unit_box(ui, &k, label, Some(now.value), unit, Dim::NONE, 70.0, "") {
                    self.change(&k, json!(v));
                }
                ui.weak("automatic").on_hover_text(now.explain(name));
            } else {
                let f = self.bind_field(&k);
                if let Some(v) = self.fx_box(ui, &k, &f, label, now.value, unit, Dim::NONE, 70.0) {
                    self.change(&k, json!(v));
                }
                if ui.small_button("Automatic").on_hover_text("Take the plant's typical value again").clicked() {
                    self.change(&k, Value::Null);
                }
            }
        });
        ui.end_row();
    }

    /// The rows of vegetation zone `z` of region `region`; none for another zone.
    pub(super) fn vegetation_rows(&mut self, ui: &mut egui::Ui, region: &str, z: &PhysicsZone) {
        let ZoneModel::Vegetation(v) = &z.model else { return };
        self.pick(ui, "model.plant", "Plant", v.plant.id(), &options(Plant::ALL.map(|p| (p.id(), p.label()))));
        self.plant_num(ui, "leaf_area_density", "Leaf area density", &v.density_resolved(), DENSITY, "a");
        self.plant_num(ui, "drag", "Drag coefficient of the leaves", &v.drag_resolved(), "", "C_d");
        let physics = self.s.regions.by_name(region).and_then(|r| self.s.physics.by_name(&r.physics));
        let up = up(physics.and_then(|c| c.gravity));
        let shadow = z.shape.shadow(up);
        text(ui, "Leaf area index", format!("{} m² of leaves over each m² of ground", short(v.leaf_area_index(&z.shape, up))));
        text(ui, "Drag length", format!("{}: little wind gets through plants several times as deep", written(v.drag_length(), "m", short)));

        self.pick(ui, "model.leaves", "Leaves over the height", v.leaves.id(), &options(LeafProfile::starts().map(|l| (l.id(), l.label()))));
        match &v.leaves {
            LeafProfile::Even => {}
            LeafProfile::Crown { densest } => self.num(ui, "model.leaves.densest", "Densest at (share of the height)", *densest, "", Dim::NONE),
            LeafProfile::Table { points } => self.leaf_table(ui, points),
        }

        self.pick(ui, "model.turbulence", "Turbulence from the plants", v.turbulence.id(), &options(CanopyTurbulence::ALL.map(|t| (t.id(), t.label()))));
        if let CanopyTurbulence::Own(c) = &v.turbulence {
            for (key, label, x) in [
                ("beta_p", "β_p (made from the wind's work)", c.beta_p),
                ("beta_d", "β_d (large eddies split into small ones)", c.beta_d),
                ("c_e4", "C_ε4 (ε with what is made)", c.c_e4),
                ("c_e5", "C_ε5 (ε with what is split)", c.c_e5),
            ] {
                self.num(ui, &format!("model.turbulence.{key}"), label, x, "", Dim::NONE);
            }
        }

        crate::app::field(ui, "Cooling by the leaves");
        crate::app::in_row(ui, |ui| {
            let typed = if v.cooling > 0.0 {
                let f = self.bind_field("model.cooling");
                self.fx_box(ui, "model.cooling", &f, "Cooling by the leaves", v.cooling, "W/m³", Dim::NONE, 70.0)
            } else {
                self.unit_box(ui, "model.cooling", "Cooling by the leaves", Some(0.0), "W/m³", Dim::NONE, 70.0, "")
            };
            if let Some(x) = typed {
                self.change("model.cooling", json!(x));
            }
        });
        ui.end_row();
        if v.cooling > 0.0 {
            let all = v.cooling * z.shape.volume();
            text(ui, "Heat taken from the air", format!("{} W over each m² of ground, {} kW in all", short(all / shadow.max(1e-300)), short(1e-3 * all)));
        }
    }

    /// The leaves over the height as a table: a height (a share of the zone's) and the leaf area
    /// density there in any unit, in each row.
    fn leaf_table(&mut self, ui: &mut egui::Ui, points: &[[f64; 2]]) {
        crate::app::field(ui, "Leaves by height");
        let grid = self.id("leaf table");
        ui.vertical(|ui| {
            egui::Grid::new(grid).num_columns(3).spacing([4.0, 2.0]).show(ui, |ui| {
                ui.weak("Height (0 to 1)").on_hover_text("A share of the zone's height: 0 at its lowest point, 1 at its highest");
                ui.weak("Leaves").on_hover_text("How dense the leaves are there, in any unit: the zone's leaf area density stays the mean over the height");
                ui.end_row();
                for (i, p) in points.iter().enumerate() {
                    for (j, what) in ["height", "leaves"].into_iter().enumerate() {
                        let key = format!("model.leaves.points.{i}.{j}");
                        if let Some(x) = self.num_box(ui, &key, what, Some(p[j]), "", Dim::NONE, 64.0, "") {
                            self.change(&key, json!(x));
                        }
                    }
                    if points.len() > 2 && ui.small_button("✕").on_hover_text("Delete this row").clicked() {
                        self.change(&format!("model.leaves.points.remove.{i}"), Value::Null);
                    }
                    ui.end_row();
                }
            });
            if ui.small_button("+ Row").on_hover_text("Add a row halfway between the last two").clicked() {
                self.change("model.leaves.points.add", Value::Null);
            }
        });
        ui.end_row();
    }
}

/// The vegetation model `model` (JSON) with setting `key` set to `new`; None for a key it does
/// not have, or for another model.
pub(super) fn model_edit(model: &Value, key: &str, new: &Value) -> Option<Value> {
    let k = key.strip_prefix("model.").filter(|_| model["type"] == "vegetation")?;
    let mut m = model.clone();
    match k {
        // a value of your own stays when the plant changes
        "plant" => m[k] = new.clone(),
        "leaf_area_density" | "drag" | "cooling" => {
            if new.is_null() {
                m.as_object_mut()?.remove(k);
            } else {
                m[k] = new.clone();
            }
        }
        "leaves" => m[k] = serde_json::to_value(LeafProfile::starts().iter().find(|l| new == l.id())?).ok()?,
        "turbulence" => m[k] = serde_json::to_value(CanopyTurbulence::ALL.iter().find(|t| new == t.id())?).ok()?,
        "leaves.points.add" => {
            let rows = m["leaves"]["points"].as_array_mut()?;
            let at = |i: usize| -> Option<[f64; 2]> { Some([rows.get(i)?[0].as_f64()?, rows.get(i)?[1].as_f64()?]) };
            let last = rows.len().checked_sub(1)?;
            let (a, b) = (at(last.checked_sub(1)?)?, at(last)?);
            rows.insert(last, json!([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]));
        }
        _ => {
            if let Some(i) = k.strip_prefix("leaves.points.remove.") {
                let i: usize = i.parse().ok()?;
                let rows = m["leaves"]["points"].as_array_mut()?;
                (i < rows.len() && rows.len() > 2).then(|| rows.remove(i))?;
            } else if let Some((i, j)) = k.strip_prefix("leaves.points.").and_then(|ij| ij.split_once('.')) {
                let (i, j): (usize, usize) = (i.parse().ok()?, j.parse().ok()?);
                *m["leaves"]["points"].get_mut(i)?.get_mut(j)? = new.clone();
            } else {
                // "leaves.densest", "turbulence.beta_p"
                let (part, field) = k.split_once('.')?;
                *m.get_mut(part)?.get_mut(field)? = new.clone();
            }
        }
    }
    Some(m)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vegetation_settings_edit_the_model() {
        let tree = json!({"type": "vegetation", "plant": "tree"});
        let edit = |m: &Value, key: &str, v: Value| model_edit(m, key, &v).unwrap_or_else(|| panic!("{key}"));
        let read = |m: &Value| match serde_json::from_value::<ZoneModel>(m.clone()).unwrap() {
            ZoneModel::Vegetation(v) => v,
            _ => unreachable!(),
        };
        // a value of your own stays with another plant, and goes back to that plant's own
        let m = edit(&tree, "model.leaf_area_density", json!(0.6));
        let m = edit(&m, "model.plant", json!("hedge"));
        assert_eq!((read(&m).density_resolved().value, read(&m).drag_resolved().value), (0.6, 0.2));
        let m = edit(&m, "model.leaf_area_density", Value::Null);
        assert_eq!((read(&m).density_resolved().value, m.get("leaf_area_density")), (4.2, None));
        // the leaves over the height
        let m = edit(&m, "model.leaves", json!("crown"));
        let m = edit(&m, "model.leaves.densest", json!(0.7));
        assert_eq!(read(&m).leaves, LeafProfile::Crown { densest: 0.7 });
        let m = edit(&m, "model.leaves", json!("table"));
        let m = edit(&m, "model.leaves.points.add", Value::Null);
        let m = edit(&m, "model.leaves.points.1.1", json!(4.0));
        assert_eq!(read(&m).leaves, LeafProfile::Table { points: vec![[0.0, 0.5], [0.6, 4.0], [0.8, 1.0], [1.0, 0.5]] });
        let m = edit(&m, "model.leaves.points.remove.2", Value::Null);
        assert!(model_edit(&m, "model.leaves.points.remove.9", &Value::Null).is_none() && model_edit(&m, "model.leaves.points.9.0", &json!(1.0)).is_none());
        assert!(read(&m).problem().is_none());
        // the turbulence they make, and their cooling
        let m = edit(&m, "model.turbulence", json!("own"));
        let m = edit(&m, "model.turbulence.beta_d", json!(4.0));
        let m = edit(&m, "model.cooling", json!(250.0));
        assert_eq!((read(&m).turbulence.constants().unwrap().beta_d, read(&m).cooling), (4.0, 250.0));
        assert!(model_edit(&m, "model.turbulence.gamma", &json!(1.0)).is_none() && model_edit(&m, "model.turbulence", &json!("mine")).is_none());
        // other models are not this file's
        assert!(model_edit(&json!({"type": "net", "drag": 1.0}), "model.drag", &json!(2.0)).is_none());
    }

    #[test]
    fn the_panel_says_what_the_leaves_come_to() {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut c = fluidcraft::case::Case { setup: fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air), ..Default::default() };
        let region = c.setup.regions.0[0].name.clone();
        let mut names = vec![];
        for (_, mut z) in crate::setuptree::new_zones([0.0; 3], 1.0) {
            if z["model"]["type"] == "vegetation" {
                z["model"]["cooling"] = json!(100.0);
                z["model"]["turbulence"] = serde_json::to_value(CanopyTurbulence::ALL[3]).unwrap();
                z["model"]["leaves"] = serde_json::to_value(&LeafProfile::starts()[names.len() % 3]).unwrap();
                let z: PhysicsZone = serde_json::from_value(z).unwrap();
                names.push(z.name.clone());
                c.setup.regions.0[0].zones.add(z);
            }
        }
        assert!(names.len() >= 3, "{names:?}");
        let ctx = egui::Context::default();
        for name in names {
            let n = crate::setuptree::SetupNode::Zone(region.clone(), name.clone());
            let mut said = vec![];
            for _ in 0..2 {
                let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(420.0, 3000.0))), ..Default::default() };
                let mut asked = None;
                let mut out = ctx.run_ui(input, |ui| asked = Some(crate::setupprops::show(ui, &c, None, &n)));
                said = crate::setupprops::tests::painted_text(&std::mem::take(&mut out.shapes));
                out.drop_without_applying_deltas();
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{name}: drawing asked for something");
            }
            let all = said.join("\n");
            assert!(!all.contains("widget ID"), "{name}: two widgets share an id");
            for part in ["Leaf area density", "m² of leaves over each m² of ground", "Drag length", "Leaves over the height", "β_d", "W over each m² of ground"] {
                assert!(all.contains(part), "{name}: no \"{part}\" in\n{all}");
            }
            // each setting once: the generic rows leave them to this file
            assert_eq!(said.iter().filter(|t| t.as_str() == "Plant").count(), 1, "{all}");
            assert!(!all.contains("Leaf area density\nLeaf area density"));
        }
        for l in [
            "Vegetation",
            "Plant",
            "Leaf area density",
            "Drag coefficient of the leaves",
            "Leaf area index",
            "Drag length",
            "Leaves over the height",
            "Turbulence from the plants",
            "Cooling by the leaves",
            "Heat taken from the air",
        ] {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "\"{l}\" has no glossary entry");
        }
    }
}
