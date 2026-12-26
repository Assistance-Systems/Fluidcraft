// SPDX-License-Identifier: AGPL-3.0-or-later
//! The settings of propeller disks and fans that are more than a number: pick lists for their
//! choices (rotation, load across the radius, where the thrust comes from, where the advance
//! speed is measured), tables for their curves (a propeller's open-water curve, a fan's
//! pressure-rise curve), and the one propeller preset with published open-water coefficients
//! (the KP505 of the KCS container ship). Every change is a `zone.set` command.

use super::super::Panel;
use crate::quantity::shown_unit;
use crate::tree::Command;
use eframe::egui;
use fluidcraft_case::setup::{Setup, ZoneShape};
use fluidcraft_case::units::Dim;
use fluidcraft_case::zones::{DiskMode, Distribution, Inflow, Rotation};
use serde_json::{json, Map, Value};

/// The choices of setting `key` of a zone model, as (value, label, why not) for a drop-down, or
/// None for a setting that is not one.
pub fn choices(key: &str) -> Option<Vec<(String, String, Option<String>)>> {
    let v: Vec<(&str, &str)> = match key {
        "rotation" => Rotation::ALL.iter().map(|r| (r.id(), r.label())).collect(),
        "distribution" => Distribution::ALL.iter().map(|d| (d.id(), d.label())).collect(),
        "mode" => DiskMode::ALL.iter().map(|m| (m.id(), m.label())).collect(),
        "inflow" => Inflow::ALL.iter().map(|i| (i.id(), i.label())).collect(),
        _ => return None,
    };
    Some(v.into_iter().map(|(v, l)| (v.to_string(), l.to_string(), None)).collect())
}

/// Whether setting `key` of zone model `model` (its JSON) is used with the model's other
/// settings: a propeller disk's thrust and torque when they are given; its open-water curve
/// and where the advance speed is measured when the curve sets them; neither, nor the load
/// across the radius, when its blade elements do (`blades`).
pub fn shown(model: &Map<String, Value>, key: &str) -> bool {
    if model.get("type").and_then(Value::as_str) != Some("actuator_disk") {
        return true;
    }
    let curve = model.get("mode").and_then(Value::as_str) == Some(DiskMode::OpenWater.id());
    let upstream = model.get("inflow").and_then(Value::as_str) == Some(Inflow::Upstream.id());
    let blades = model.get("mode").and_then(Value::as_str) == Some(DiskMode::BladeElement.id());
    match key {
        "thrust" | "torque" => !curve && !blades,
        "distribution" => !blades,
        "open_water" | "inflow" => curve,
        "upstream_diameters" => curve && upstream,
        _ => true,
    }
}

/// A column of a curve table: the field of each row, its heading and its unit.
pub type Column = (&'static str, &'static str, &'static str);

/// The columns of curve setting `key` of a model of type `model` ("actuator_disk", "fan"), or
/// None for a setting that is not a curve.
pub fn columns(model: &str, key: &str) -> Option<&'static [Column]> {
    match (model, key) {
        ("actuator_disk", "open_water") => Some(&[("j", "J", ""), ("kt", "KT", ""), ("kq", "KQ", "")]),
        ("fan", "curve") => Some(&[("flow", "Volume flow", "m³/s"), ("pressure_rise", "Pressure rise", "Pa")]),
        _ => None,
    }
}

/// A change to a curve table.
#[derive(Clone, Debug, PartialEq)]
pub enum TableEdit {
    /// Row, field and its new value.
    Set(usize, &'static str, f64),
    Delete(usize),
    /// A row after the last: the last row one step on (the step between the last two rows of
    /// the first column, or 0.1), or zeros in an empty table.
    Add,
}

/// `rows` (a curve's JSON rows, with `cols`) after `edit`, sorted by the first column.
pub fn edited(rows: &[Value], cols: &[Column], edit: &TableEdit) -> Vec<Value> {
    let mut t = rows.to_vec();
    let first = cols[0].0;
    let x = |r: &Value| r.get(first).and_then(Value::as_f64).unwrap_or(f64::NAN);
    match edit {
        TableEdit::Set(i, f, v) => {
            if let Some(r) = t.get_mut(*i) {
                r[*f] = json!(v);
            }
        }
        TableEdit::Delete(i) => {
            if *i < t.len() {
                t.remove(*i);
            }
        }
        TableEdit::Add => {
            let row = match t.as_slice() {
                [] => Value::Object(cols.iter().map(|c| (c.0.to_string(), json!(0.0))).collect()),
                [.., last] => {
                    let step = match t.as_slice() {
                        [.., a, b] if x(b) > x(a) => x(b) - x(a),
                        _ => 0.1,
                    };
                    let mut r = last.clone();
                    r[first] = json!(x(last) + step);
                    r
                }
            };
            t.push(row);
        }
    }
    t.sort_by(|a, b| x(a).total_cmp(&x(b)));
    t
}

/// A propeller whose open-water coefficients are published.
pub struct Preset {
    /// Its name on the button.
    pub label: &'static str,
    /// Where the coefficients come from, for the button's tooltip.
    pub source: &'static str,
    /// Hub radius over tip radius.
    pub hub_ratio: f64,
    pub rotation: Rotation,
    /// (J, KT, KQ).
    pub rows: &'static [(f64, f64, f64)],
}

/// The KP505, the propeller of the KRISO container ship (KCS): five blades, 0.25 m across at
/// model scale, hub ratio 0.18, right-handed. Open-water tests in the 400 m towing tank of the
/// Ship Research Institute (now NMRI), Japan, as tabulated by Çınar, Dikmen & Uçar (2025),
/// Journal of Naval Sciences and Engineering 21(1), 25–49, Table 4 (test columns; 10KQ / 10
/// here), from Tsukada et al. (2000); the data of the Gothenburg 2010 and Tokyo 2015 workshops.
pub const KP505: Preset = Preset {
    label: "KP505 (KCS)",
    source: "The KCS container ship's propeller KP505 (5 blades, hub ratio 0.18, right-handed): open-water tests at the Ship Research Institute (now NMRI), Japan, as tabulated by Çınar, Dikmen & Uçar (2025), J. Naval Sciences and Engineering 21(1), Table 4. Sets the curve, the hub (0.18 of the radius), the rotation (clockwise seen from behind) and the propeller load distribution.",
    hub_ratio: 0.18,
    rotation: Rotation::Clockwise,
    rows: &[(0.1, 0.482, 0.0678), (0.2, 0.435, 0.0622), (0.3, 0.387, 0.0557), (0.4, 0.336, 0.0497), (0.5, 0.285, 0.0437), (0.6, 0.235, 0.0376), (0.7, 0.185, 0.0311), (0.8, 0.137, 0.0247)],
};

/// The `zone.set` command that makes propeller disk `name` of region `region` the propeller of
/// `preset`: its open-water curve, hub, rotation and the propeller load distribution. The rotation
/// rate is left as it is.
pub fn preset_edit(s: &Setup, region: &str, name: &str, preset: &Preset) -> Option<(&'static str, Value)> {
    let z = s.regions.by_name(region)?.zones.by_name(name)?;
    let ZoneShape::Cylinder { radius, .. } = z.shape else { return None };
    let mut j = serde_json::to_value(z).ok()?;
    j.as_object_mut()?.remove("provenance");
    let m = j["model"].as_object_mut()?;
    if m.get("type").and_then(Value::as_str) != Some("actuator_disk") {
        return None;
    }
    m.insert("mode".into(), json!(DiskMode::OpenWater.id()));
    m.insert("open_water".into(), preset.rows.iter().map(|(j, kt, kq)| json!({"j": j, "kt": kt, "kq": kq})).collect());
    m.insert("hub_radius".into(), json!(preset.hub_ratio * radius));
    m.insert("rotation".into(), json!(preset.rotation.id()));
    m.insert("distribution".into(), json!(Distribution::Optimum.id()));
    Some(("zone.set", json!({ "region": region, "zone": j })))
}

impl Panel<'_> {
    /// A row with curve setting `key` ("model.<setting>") of zone `name` of region `region` as an
    /// editable table of `rows` in `cols`: each change sets the whole curve, sorted by its first
    /// column. A propeller's open-water curve can start from a published propeller.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn curve_table(&mut self, ui: &mut egui::Ui, region: &str, name: &str, key: &str, label: &str, rows: &[Value], cols: &[Column]) {
        crate::app::field(ui, label);
        let mut edit = None;
        let mut preset = None;
        let grid = self.id(&format!("{key} table"));
        ui.vertical(|ui| {
            if rows.is_empty() {
                ui.weak(if key == "model.open_water" {
                    "Empty: type the propeller's open-water curve (J, KT, KQ from its open-water test or its maker), or start from a published propeller"
                } else {
                    "Empty: type the fan's curve (its pressure rise at each volume flow, from its data sheet)"
                });
            } else {
                egui::Grid::new(grid).num_columns(cols.len() + 1).spacing([4.0, 2.0]).show(ui, |ui| {
                    for (_, heading, unit) in cols {
                        let unit = shown_unit(unit, Dim::NONE);
                        crate::app::field(ui, &if unit.is_empty() { heading.to_string() } else { format!("{heading} ({unit})") });
                    }
                    ui.end_row();
                    for (i, row) in rows.iter().enumerate() {
                        for (f, heading, unit) in cols {
                            let v = row.get(*f).and_then(Value::as_f64);
                            if let Some(x) = self.bare_box(ui, &format!("{key}.{i}.{f}"), heading, v, unit, Dim::NONE, 64.0, "") {
                                edit = Some(TableEdit::Set(i, f, x));
                            }
                        }
                        if ui.small_button("✕").on_hover_text("Delete this row").clicked() {
                            edit = Some(TableEdit::Delete(i));
                        }
                        ui.end_row();
                    }
                });
            }
            crate::app::in_row(ui, |ui| {
                if ui.small_button("+ Row").on_hover_text("Add a row after the last one").clicked() {
                    edit = Some(TableEdit::Add);
                }
                if key == "model.open_water" && ui.small_button(KP505.label).on_hover_text(KP505.source).clicked() {
                    preset = Some(&KP505);
                }
            });
        });
        ui.end_row();
        if let Some(e) = edit {
            self.change(key, Value::Array(edited(rows, cols, &e)));
        }
        if let Some(p) = preset {
            match preset_edit(self.s, region, name, p) {
                Some((id, v)) => self.out.commands.push(Command::Exec(id.into(), v)),
                None => self.out.errors.push(format!("{} cannot be set on {name}: it needs a propeller disk in a cylinder", p.label)),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::zones::{ActuatorDisk, PhysicsZone, ZoneModel};

    #[test]
    fn disk_choices_are_pick_lists() {
        let r = choices("rotation").unwrap();
        assert_eq!(r.iter().map(|c| c.0.as_str()).collect::<Vec<_>>(), ["clockwise", "anticlockwise"]);
        assert!(r[0].1.contains("right-handed"));
        for k in ["distribution", "inflow"] {
            assert_eq!(choices(k).unwrap().len(), 2, "{k}");
        }
        assert_eq!(choices("mode").unwrap().len(), 3);
        assert!(choices("thrust").is_none());
    }

    #[test]
    fn a_disk_shows_the_settings_its_mode_uses() {
        let model = |d: ActuatorDisk| serde_json::to_value(ZoneModel::ActuatorDisk(d)).unwrap().as_object().unwrap().clone();
        let given = model(ActuatorDisk::default());
        assert!(shown(&given, "thrust") && shown(&given, "rpm") && !shown(&given, "open_water") && !shown(&given, "upstream_diameters"));
        let curve = model(ActuatorDisk { mode: DiskMode::OpenWater, inflow: Inflow::Upstream, ..Default::default() });
        assert!(!shown(&curve, "thrust") && shown(&curve, "open_water") && shown(&curve, "inflow") && shown(&curve, "upstream_diameters"));
        let blades = model(ActuatorDisk { mode: DiskMode::BladeElement, ..Default::default() });
        assert!(!shown(&blades, "thrust") && !shown(&blades, "distribution") && !shown(&blades, "open_water") && shown(&blades, "rpm") && shown(&blades, "rotation"));
        let fan = json!({"type": "fan", "curve": [], "hub_radius": 0.0});
        assert!(shown(fan.as_object().unwrap(), "curve"));
    }

    #[test]
    fn curve_tables_are_edited_row_by_row_and_kept_in_order() {
        let cols = columns("actuator_disk", "open_water").unwrap();
        assert!(columns("fan", "open_water").is_none() && columns("fan", "curve").is_some());
        let t = edited(&[], cols, &TableEdit::Add);
        assert_eq!(t, [json!({"j": 0.0, "kt": 0.0, "kq": 0.0})]);
        let t = edited(&t, cols, &TableEdit::Set(0, "kt", 0.5));
        let t = edited(&t, cols, &TableEdit::Add);
        assert_eq!(t[1], json!({"j": 0.1, "kt": 0.5, "kq": 0.0}));
        let t = edited(&t, cols, &TableEdit::Add);
        assert!((t[2]["j"].as_f64().unwrap() - 0.2).abs() < 1e-12);
        // a J typed out of order moves its row into place
        let t = edited(&t, cols, &TableEdit::Set(0, "j", 0.15));
        let js: Vec<f64> = t.iter().map(|r| r["j"].as_f64().unwrap()).collect();
        assert_eq!(js[0], 0.1);
        assert_eq!(js[1], 0.15);
        let t = edited(&t, cols, &TableEdit::Delete(1));
        assert_eq!(t.len(), 2);
    }

    #[test]
    fn the_kp505_preset_makes_the_disk_that_propeller() {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut s = fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let r = s.regions.0[0].name.clone();
        s.regions.0[0].zones.add(PhysicsZone {
            name: "Prop".into(),
            shape: ZoneShape::Cylinder { centre: [0.0; 3], axis: [-1.0, 0.0, 0.0], radius: 0.125, length: 0.03 },
            model: ZoneModel::ActuatorDisk(ActuatorDisk::default()),
            refine: Default::default(),
            provenance: Default::default(),
        });
        let (id, p) = preset_edit(&s, &r, "Prop", &KP505).unwrap();
        let e: fluidcraft_case::setup::SetupEdit = serde_json::from_value(json!({"command": id, "region": r, "zone": p["zone"]})).unwrap();
        s.apply(e).unwrap();
        let z = s.regions.0[0].zones.by_name("Prop").unwrap();
        let ZoneModel::ActuatorDisk(d) = &z.model else { panic!() };
        assert_eq!((d.mode, d.rotation, d.distribution, d.open_water.len()), (DiskMode::OpenWater, Rotation::Clockwise, Distribution::Optimum, 8));
        assert!((d.hub_radius - 0.0225).abs() < 1e-12);
        // the published efficiency at J = 0.7 is 0.665
        let (kt, kq, inside) = d.coefficients(0.7).unwrap();
        assert!(inside && (0.7 * kt / (2.0 * std::f64::consts::PI * kq) - 0.665).abs() < 0.005);
        // what is left to set is the rotation rate
        assert!(z.problem().is_some_and(|p| p.contains("rotation rate")), "{:?}", z.problem());
    }
}
