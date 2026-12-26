// SPDX-License-Identifier: AGPL-3.0-or-later
//! The blades of a propeller disk on its blade elements and of an actuator line: their number,
//! the rotor type, pitch, tip and hub loss, reference speed and (disk) which velocity the
//! sections see; the blade's table along its radius (r/R, chord/R, twist, aerofoil) and its
//! polars (α, C_L, C_D) as editable tables; buttons that start the blade from a published rotor
//! (`zone.blade_preset`); an actuator line's points and Gaussian width. Every change is a
//! `zone.set` command; a disk switched to its blade elements gets its blades with the first edit.

use super::super::{text, Panel};
use super::curves::{edited, Column, TableEdit};
use crate::tree::Command;
use eframe::egui;
use fluidcraft_case::blades::{presets, Blades, RotorKind, Sampling, TipLoss};
use fluidcraft_case::units::Dim;
use fluidcraft_case::zones::{DiskMode, PhysicsZone, ZoneModel};
use serde_json::{json, Map, Value};

/// The columns of a blade's table along its radius (its aerofoil is picked in a column of its
/// own).
pub const SECTION_COLUMNS: [Column; 3] = [("r", "r/R", ""), ("chord", "Chord/R", ""), ("twist", "Twist", "°")];
/// The columns of a polar.
pub const POLAR_COLUMNS: [Column; 3] = [("alpha", "α", "°"), ("cl", "C_L", ""), ("cd", "C_D", "")];

/// Whether the generic zone panel shows setting `key` of zone model `model` (its JSON): a rotor's
/// blades, and an actuator line's points, Gaussian width and starting azimuth, have their rows
/// here.
pub fn shown(model: &Map<String, Value>, key: &str) -> bool {
    match model.get("type").and_then(Value::as_str) {
        Some("actuator_line") => !matches!(key, "blades" | "points" | "width" | "azimuth"),
        Some("actuator_disk") => key != "blades",
        _ => true,
    }
}

/// `all` as (value, label, why not) for a drop-down.
fn listed<T: Copy>(all: &[T], id: fn(T) -> &'static str, label: fn(T) -> &'static str) -> Vec<(String, String, Option<String>)> {
    all.iter().map(|&x| (id(x).to_string(), label(x).to_string(), None)).collect()
}

/// `blades` (a rotor's blades as JSON) with polar `old` named `new`, and the sections that used
/// it following.
pub fn renamed(blades: &Value, old: &str, new: &str) -> Value {
    let mut b = blades.clone();
    for p in b["polars"].as_array_mut().into_iter().flatten() {
        if p["name"] == old {
            p["name"] = json!(new);
        }
    }
    for s in b["sections"].as_array_mut().into_iter().flatten() {
        if s["aerofoil"] == old {
            s["aerofoil"] = json!(new);
        }
    }
    b
}

/// The zone model `model` (JSON) of a rotor (a propeller disk or an actuator line) with its blade
/// setting `key` ("model.blades", "model.blades.<setting>", "model.points", "model.width",
/// "model.azimuth") set to
/// `new`; null puts an optional setting back to automatic. A disk without blades gets them, the
/// defaults, with its first blade edit. None for other keys and models.
pub(super) fn model_edit(model: &Value, key: &str, new: &Value) -> Option<Value> {
    let k = key.strip_prefix("model.")?;
    if !matches!(model.get("type").and_then(Value::as_str), Some("actuator_disk" | "actuator_line")) {
        return None;
    }
    // a count is a whole number however it was typed
    let whole = |v: &Value| v.as_f64().map(|x| json!(x.round().max(0.0) as u64));
    let mut m = model.clone();
    match k {
        "blades" => m["blades"] = new.clone(),
        "azimuth" if m["type"] == "actuator_line" => m[k] = json!(new.as_f64()?),
        "points" | "width" if m["type"] == "actuator_line" => {
            let v = if k == "points" { whole(new) } else { new.as_f64().map(|x| json!(x)) };
            match v {
                Some(v) => m[k] = v,
                None => {
                    m.as_object_mut()?.remove(k);
                }
            }
        }
        _ => {
            let f = k.strip_prefix("blades.")?;
            if m.get("blades").is_none_or(Value::is_null) {
                m["blades"] = serde_json::to_value(Blades::default()).ok()?;
            }
            let b = m["blades"].as_object_mut()?;
            match f {
                "count" => {
                    b.insert(f.into(), whole(new)?);
                }
                "reference_speed" if new.is_null() => {
                    b.remove(f);
                }
                "kind" | "pitch" | "sections" | "polars" | "tip_loss" | "hub_loss" | "reference_speed" | "sampling" => {
                    b.insert(f.into(), new.clone());
                }
                _ => return None,
            }
        }
    }
    Some(m)
}

impl Panel<'_> {
    /// A row with a number kept as typed (degrees stay degrees), `unit` shown after it.
    pub(super) fn plain_num(&mut self, ui: &mut egui::Ui, key: &str, label: &str, v: f64, unit: &str) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(x) = self.num_box(ui, key, label, Some(v), "", Dim::NONE, 90.0, "") {
                self.change(key, json!(x));
            }
            crate::app::unit_after(ui, unit);
        });
        ui.end_row();
    }

    /// The rows of a rotor's blades, under the zone's other settings: a propeller disk on its
    /// blade elements or an actuator line.
    pub(super) fn blade_rows(&mut self, ui: &mut egui::Ui, region: &str, z: &PhysicsZone) {
        let (blades, line) = match &z.model {
            ZoneModel::ActuatorDisk(d) if d.mode == DiskMode::BladeElement => (d.blades.clone(), None),
            ZoneModel::ActuatorLine(l) => (Some(l.blades.clone()), Some(l)),
            _ => return,
        };
        let missing = blades.is_none();
        let b = blades.unwrap_or_default();
        let json = serde_json::to_value(&b).unwrap_or_default();
        crate::app::field(ui, "Start from");
        crate::app::in_row(ui, |ui| {
            for p in presets() {
                if ui.small_button(p.label).on_hover_text(p.source).clicked() {
                    self.out.commands.push(Command::Exec("zone.blade_preset".into(), json!({"region": region, "zone": z.name, "preset": p.id})));
                }
            }
        });
        ui.end_row();
        if missing {
            text(ui, "", egui::RichText::new("No blades yet: start from a published rotor, or set them below (the first change adds them)").weak());
        }
        self.plain_num(ui, "model.blades.count", "Number of blades", b.count as f64, "");
        if let Some(k) = self.combo_row(ui, "model.blades.kind", "Rotor type", b.kind.id(), &listed(&RotorKind::ALL, RotorKind::id, RotorKind::label)) {
            self.change("model.blades.kind", json!(k));
        }
        self.plain_num(ui, "model.blades.pitch", "Blade pitch", b.pitch, "°");
        if let Some(t) = self.combo_row(ui, "model.blades.tip_loss", "Tip loss", b.tip_loss.id(), &listed(&TipLoss::ALL, TipLoss::id, TipLoss::label)) {
            self.change("model.blades.tip_loss", json!(t));
        }
        self.check(ui, "model.blades.hub_loss", "Hub loss", b.hub_loss, None);
        self.optional_num(
            ui,
            "model.blades.reference_speed",
            "Reference speed",
            b.reference_speed,
            "m/s",
            Dim::VELOCITY,
            "the fastest inlet's",
            "Back to the speed of the region's fastest inlet",
        );
        if line.is_none() {
            if let Some(s) = self.combo_row(ui, "model.blades.sampling", "Velocity at the blades", b.sampling.id(), &listed(&Sampling::ALL, Sampling::id, Sampling::label)) {
                self.change("model.blades.sampling", json!(s));
            }
        }
        self.section_table(ui, &json);
        self.polar_tables(ui, &json);
        if let Some(l) = line {
            self.optional_num(
                ui,
                "model.points",
                "Line points",
                l.points.map(f64::from),
                "",
                Dim::NONE,
                "automatic",
                "Back to about one point per cell along the blade, at least 20",
            );
            self.optional_num(ui, "model.width", "Gaussian width ε", l.width, "m", Dim::LENGTH, "2 cells", "Back to twice the cell size at the rotor (Troldborg 2008)");
            self.plain_num(ui, "model.azimuth", "Starting azimuth", l.azimuth, "°");
        }
    }

    /// A row with a drop-down; the value picked.
    fn combo_row(&mut self, ui: &mut egui::Ui, key: &str, label: &str, current: &str, options: &[(String, String, Option<String>)]) -> Option<String> {
        crate::app::field(ui, label);
        let v = self.combo(ui, key, current, options, 230.0);
        ui.end_row();
        v
    }

    /// The blade's table along its radius: r/R, chord/R and twist as numbers, the aerofoil picked
    /// among the blade's polars. Each change sets the whole table, sorted by r/R.
    fn section_table(&mut self, ui: &mut egui::Ui, blades: &Value) {
        crate::app::field(ui, "Blade sections");
        let rows = blades["sections"].as_array().cloned().unwrap_or_default();
        let names: Vec<String> = blades["polars"].as_array().into_iter().flatten().filter_map(|p| p["name"].as_str().map(String::from)).collect();
        let first = match names.first() {
            Some(n) => format!("the first polar ({n})"),
            None => "thin aerofoil (2πα)".to_string(),
        };
        let mut options = vec![(String::new(), first, None)];
        options.extend(names.iter().map(|n| (n.clone(), n.clone(), None)));
        let mut edit = None;
        let mut aerofoil = None;
        let grid = self.id("blade sections table");
        ui.vertical(|ui| {
            if rows.is_empty() {
                ui.weak("Empty: type the blade from the root to the tip (r/R, chord/R, twist in degrees, from its drawing or report), or start from a published rotor");
            } else {
                egui::Grid::new(grid).num_columns(SECTION_COLUMNS.len() + 2).spacing([4.0, 2.0]).show(ui, |ui| {
                    for (_, heading, unit) in SECTION_COLUMNS {
                        crate::app::field(ui, &if unit.is_empty() { heading.to_string() } else { format!("{heading} ({unit})") });
                    }
                    crate::app::field(ui, "Aerofoil");
                    ui.end_row();
                    for (i, row) in rows.iter().enumerate() {
                        for (f, heading, _) in SECTION_COLUMNS {
                            let v = row.get(f).and_then(Value::as_f64);
                            // as typed: the twist in degrees
                            if let Some(x) = self.num_box(ui, &format!("model.blades.sections.{i}.{f}"), heading, v, "", Dim::NONE, 56.0, "") {
                                edit = Some(TableEdit::Set(i, f, x));
                            }
                        }
                        let current = row["aerofoil"].as_str().unwrap_or("");
                        if let Some(a) = self.combo(ui, &format!("model.blades.sections.{i}.aerofoil"), current, &options, 110.0) {
                            aerofoil = Some((i, a));
                        }
                        if ui.small_button("✕").on_hover_text("Delete this section").clicked() {
                            edit = Some(TableEdit::Delete(i));
                        }
                        ui.end_row();
                    }
                });
            }
            if ui.small_button("+ Section").on_hover_text("Add a section after the last one").clicked() {
                edit = Some(TableEdit::Add);
            }
        });
        ui.end_row();
        if let Some(e) = edit {
            self.change("model.blades.sections", Value::Array(edited(&rows, &SECTION_COLUMNS, &e)));
        }
        if let Some((i, a)) = aerofoil {
            let mut t = rows;
            t[i]["aerofoil"] = json!(a);
            self.change("model.blades.sections", Value::Array(t));
        }
    }

    /// The blade's polars, each a table of α, C_L and C_D (sorted by α) under its name, which the
    /// sections pick; renaming one renames it in the sections.
    fn polar_tables(&mut self, ui: &mut egui::Ui, blades: &Value) {
        let polars = blades["polars"].as_array().cloned().unwrap_or_default();
        let mut set = None;
        for (k, p) in polars.iter().enumerate() {
            let name = p["name"].as_str().unwrap_or("").to_string();
            let rows = p["rows"].as_array().cloned().unwrap_or_default();
            crate::app::field(ui, &format!("Polar {}", k + 1));
            let mut edit = None;
            let grid = self.id(&format!("polar {k} table"));
            ui.vertical(|ui| {
                crate::app::in_row(ui, |ui| {
                    ui.weak("Name");
                    let others: Vec<String> = polars.iter().enumerate().filter(|(j, _)| *j != k).filter_map(|(_, q)| q["name"].as_str().map(String::from)).collect();
                    let check = move |t: &str| {
                        if t.trim().is_empty() {
                            Err("a polar needs a name, which the sections use".to_string())
                        } else if others.iter().any(|o| o == t.trim()) {
                            Err(format!("another polar is named \"{}\"", t.trim()))
                        } else {
                            Ok(())
                        }
                    };
                    if let Some(new) = self.text_box(ui, &format!("model.blades.polars.{k}.name"), "Polar name", &name, 120.0, "", &check) {
                        set = Some(renamed(blades, &name, &new));
                    }
                    if ui.small_button("Delete polar").on_hover_text("Delete this polar (sections that use it fall back to the first polar)").clicked() {
                        let mut b = renamed(blades, &name, "");
                        if let Some(a) = b["polars"].as_array_mut() {
                            a.remove(k);
                        }
                        set = Some(b);
                    }
                });
                if let Some(s) = p["source"].as_str().filter(|s| !s.is_empty()) {
                    ui.add(egui::Label::new(egui::RichText::new(s).weak()).wrap());
                }
                if rows.is_empty() {
                    ui.weak(
                        "Empty: type the section's lift and drag coefficients against its angle of attack (from wind-tunnel tests at the blade's Reynolds number, or a panel code)",
                    );
                } else {
                    egui::Grid::new(grid).num_columns(POLAR_COLUMNS.len() + 1).spacing([4.0, 2.0]).show(ui, |ui| {
                        for (_, heading, unit) in POLAR_COLUMNS {
                            crate::app::field(ui, &if unit.is_empty() { heading.to_string() } else { format!("{heading} ({unit})") });
                        }
                        ui.end_row();
                        for (i, row) in rows.iter().enumerate() {
                            for (f, heading, _) in POLAR_COLUMNS {
                                let v = row.get(f).and_then(Value::as_f64);
                                if let Some(x) = self.num_box(ui, &format!("model.blades.polars.{k}.{i}.{f}"), heading, v, "", Dim::NONE, 56.0, "") {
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
                if ui.small_button("+ Row").on_hover_text("Add a row after the last one").clicked() {
                    edit = Some(TableEdit::Add);
                }
            });
            ui.end_row();
            if let Some(e) = edit {
                let mut t = polars.clone();
                t[k]["rows"] = Value::Array(edited(&rows, &POLAR_COLUMNS, &e));
                self.change("model.blades.polars", Value::Array(t));
            }
        }
        crate::app::field(ui, if polars.is_empty() { "Polars" } else { "" });
        crate::app::in_row(ui, |ui| {
            if polars.is_empty() {
                ui.weak("None: every section takes the thin-aerofoil default (C_L = 2πα, C_D = 0.01)");
            }
            if ui.small_button("+ Polar").on_hover_text("Add a polar for the sections to use").clicked() {
                let taken = |n: &str| polars.iter().any(|p| p["name"] == n);
                let name = (1..).map(|i| format!("Aerofoil {i}")).find(|n| !taken(n)).unwrap_or_default();
                let mut t = polars.clone();
                t.push(json!({"name": name, "rows": []}));
                self.change("model.blades.polars", Value::Array(t));
            }
        });
        ui.end_row();
        if let Some(b) = set {
            self.change("model.blades", b);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blade_settings_edit_the_rotor() {
        // a disk switched to its blade elements gets its blades with the first change
        let disk = json!({"type": "actuator_disk", "mode": "blade_element", "rpm": 300.0});
        let d = model_edit(&disk, "model.blades.count", &json!(4.0)).unwrap();
        assert_eq!(d["blades"]["count"], 4);
        let d = model_edit(&d, "model.blades.kind", &json!("turbine")).unwrap();
        let d = model_edit(&d, "model.blades.reference_speed", &json!(10.0)).unwrap();
        assert_eq!(d["blades"]["reference_speed"], 10.0);
        let d = model_edit(&d, "model.blades.reference_speed", &Value::Null).unwrap();
        assert!(d["blades"].get("reference_speed").is_none());
        let ZoneModel::ActuatorDisk(a) = serde_json::from_value(d).unwrap() else { panic!() };
        let b = a.blades.unwrap();
        assert_eq!((b.count, b.kind), (4, RotorKind::Turbine));
        // an actuator line's points (whole) and width, set and back to automatic
        let line = json!({"type": "actuator_line", "rpm": 60.0, "blades": {"count": 3}});
        let l = model_edit(&line, "model.points", &json!(40.4)).unwrap();
        assert_eq!(l["points"], 40);
        let l = model_edit(&l, "model.width", &json!(0.05)).unwrap();
        let ZoneModel::ActuatorLine(al) = serde_json::from_value(l.clone()).unwrap() else { panic!() };
        assert_eq!((al.points, al.width), (Some(40), Some(0.05)));
        let l = model_edit(&l, "model.points", &Value::Null).unwrap();
        assert!(l.get("points").is_none() && l["width"] == 0.05);
        assert_eq!(model_edit(&l, "model.azimuth", &json!(30.0)).unwrap()["azimuth"], 30.0);
        // a disk has no points; other models and settings are not this file's
        assert!(model_edit(&disk, "model.points", &json!(3.0)).is_none());
        assert!(model_edit(&disk, "model.blades.colour", &json!(1.0)).is_none());
        assert!(model_edit(&json!({"type": "porous"}), "model.blades.count", &json!(3.0)).is_none());
        assert!(model_edit(&disk, "model.rpm", &json!(3.0)).is_none());
    }

    #[test]
    fn a_rotor_shows_its_blades_in_rows_of_their_own() {
        let line = json!({"type": "actuator_line", "rpm": 60.0, "blades": {}, "points": 30});
        let l = line.as_object().unwrap();
        assert!(!shown(l, "blades") && !shown(l, "points") && !shown(l, "width") && !shown(l, "azimuth") && shown(l, "rpm") && shown(l, "rotation"));
        let disk = json!({"type": "actuator_disk", "blades": {}});
        assert!(!shown(disk.as_object().unwrap(), "blades") && shown(disk.as_object().unwrap(), "rpm"));
        assert!(shown(json!({"type": "fan"}).as_object().unwrap(), "blades"));
    }

    #[test]
    fn sections_keep_their_aerofoils_and_polars_their_users() {
        let rows = vec![json!({"r": 0.2, "chord": 0.1, "twist": 20.0, "aerofoil": "S826"}), json!({"r": 0.6, "chord": 0.08, "twist": 8.0, "aerofoil": "S826"})];
        // a section added after the last steps r/R on and keeps the aerofoil
        let t = edited(&rows, &SECTION_COLUMNS, &TableEdit::Add);
        assert!((t[2]["r"].as_f64().unwrap() - 1.0).abs() < 1e-12 && t[2]["aerofoil"] == "S826");
        // an r/R typed out of order moves its row into place
        let t = edited(&t, &SECTION_COLUMNS, &TableEdit::Set(0, "r", 0.8));
        assert_eq!(t.iter().map(|r| r["r"].as_f64().unwrap()).collect::<Vec<_>>(), [0.6, 0.8, 1.0]);
        let b = json!({"sections": t, "polars": [{"name": "S826", "rows": []}, {"name": "Cylinder", "rows": []}]});
        let r = renamed(&b, "S826", "S826 (Re 1e5)");
        assert!(r["sections"].as_array().unwrap().iter().all(|s| s["aerofoil"] == "S826 (Re 1e5)"));
        assert_eq!(r["polars"][0]["name"], "S826 (Re 1e5)");
        assert_eq!(r["polars"][1]["name"], "Cylinder");
        let blades: Blades = serde_json::from_value(r).unwrap();
        assert!(blades.problem().is_some_and(|p| p.contains("needs at least two rows")), "{:?}", blades.problem());
    }
}
