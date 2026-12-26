// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a region's physics zones (porous media, propeller disks, rotating frames,
//! actuator lines, vegetation): the zone's shape and its model's settings, each change a `zone.set` command.
//!
//! The model's settings are shown from its JSON, so a model that gains a setting shows it here
//! without a change to this panel; [`setting_label`] gives the known ones their words and units.

use super::{text, Panel};
use eframe::egui;
use fluidcraft_case::setup::{Setup, ZoneShape};
use fluidcraft_case::units::Dim;
use fluidcraft_case::zones::{PhysicsZone, ZoneModel};
use serde_json::{json, Value};

mod blades;
mod curves;
mod porous;
mod refine;
mod vegetation;

/// The label (with its unit, if any) and the unit setting `key` of zone model `model` (its id) is
/// typed in.
pub fn setting_label(model: &str, key: &str) -> (String, &'static str, Dim) {
    let (label, unit, dim) = match (model, key) {
        // settings two models share a key for
        ("rotating", "mode") => ("Rotor motion", "", Dim::NONE),
        ("actuator_disk", "mode") => ("Thrust from", "", Dim::NONE),
        ("actuator_disk", "open_water") => ("Open-water curve", "", Dim::NONE),
        (_, "viscous") => ("Viscous resistance 1/K", "1/m²", Dim::NONE),
        (_, "inertial") => ("Inertial resistance C2", "1/m", Dim::NONE),
        (_, "direction_1") => ("First principal direction", "", Dim::NONE),
        (_, "direction_2") => ("Second principal direction", "", Dim::NONE),
        (_, "porosity") => ("Porosity", "", Dim::NONE),
        (_, "twine_diameter") => ("Twine diameter", "m", Dim::LENGTH),
        (_, "bar_length") => ("Mesh bar length (knot to knot)", "m", Dim::LENGTH),
        (_, "bottom") => ("Net across the bottom", "", Dim::NONE),
        (_, "open_water") => ("Net in open water (flow passes around)", "", Dim::NONE),
        (_, "thrust") => ("Thrust", "N", Dim::NONE),
        (_, "torque") => ("Torque", "N·m", Dim::NONE),
        (_, "hub_radius") => ("Hub radius", "m", Dim::LENGTH),
        // kept in rpm: shown and typed in rpm, or in any unit of an angular speed (num_in_unit)
        (_, "rpm") => ("Rotation rate", "rpm", Dim::ANGULAR_VELOCITY),
        (_, "origin") => ("Axis origin", "m", Dim::LENGTH),
        (_, "axis") => ("Axis direction", "", Dim::NONE),
        (_, "rotation") => ("Rotation seen from behind", "", Dim::NONE),
        (_, "distribution") => ("Load across the radius", "", Dim::NONE),
        (_, "inflow") => ("Advance speed measured", "", Dim::NONE),
        (_, "upstream_diameters") => ("Plane upstream of the disk", "D", Dim::NONE),
        (_, "curve") => ("Fan curve", "", Dim::NONE),
        _ => return (sentence(key), "", Dim::NONE),
    };
    (label.to_string(), unit, dim)
}

fn sentence(key: &str) -> String {
    let t = key.replace('_', " ");
    let mut c = t.chars();
    match c.next() {
        Some(f) => f.to_uppercase().chain(c).collect(),
        None => t,
    }
}

pub(super) fn shape_id(s: &ZoneShape) -> &'static str {
    match s {
        ZoneShape::Sphere { .. } => "sphere",
        ZoneShape::Box { .. } => "box",
        ZoneShape::Cylinder { .. } => "cylinder",
        ZoneShape::TurnedBox { .. } => "turned_box",
    }
}

/// The shapes a zone can have, as a list offers them: kind and name.
pub(super) const SHAPES: [(&str, &str); 4] = [("sphere", "Sphere"), ("box", "Box"), ("turned_box", "Turned box"), ("cylinder", "Cylinder")];

/// `shape` turned into a shape of kind `kind`, keeping its place and size as far as it can.
pub(super) fn reshaped(shape: &ZoneShape, kind: &str) -> Option<ZoneShape> {
    if kind == shape_id(shape) {
        return Some(shape.clone());
    }
    let (lo, hi) = shape.bounds();
    let centre = [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]));
    let half = (0..3).map(|a| 0.5 * (hi[a] - lo[a])).fold(0.0, f64::max);
    Some(match kind {
        "sphere" => ZoneShape::Sphere { centre, radius: half },
        "box" => ZoneShape::Box { min: lo, max: hi },
        "cylinder" => ZoneShape::Cylinder { centre, axis: [1.0, 0.0, 0.0], radius: half, length: half },
        "turned_box" => ZoneShape::TurnedBox { centre, size: [0, 1, 2].map(|a| hi[a] - lo[a]), turn: 0.0 },
        _ => return None,
    })
}

/// What the lattice Boltzmann solver, the case's own, leaves out of zone `z`: nothing is said when it takes it all.
fn on_the_lattice(ui: &mut egui::Ui, z: &PhysicsZone) {
    if fluidcraft::zones::left_out(z).is_some() {
        let t = "The lattice Boltzmann solver leaves this zone out: use the finite-volume solver";
        text(ui, "", egui::RichText::new(t).color(crate::preflight::WARN));
    } else if matches!(z.model, ZoneModel::Vegetation(_)) {
        let t = "On the lattice the eddies behind the leaves are in the flow itself: the turbulence constants are not used";
        text(ui, "", egui::RichText::new(t).weak());
    }
}

impl Panel<'_> {
    /// The rows of a shape's own numbers: `key` is the shape's in the panel's object ("shape"), `indent` goes before
    /// each label.
    pub(super) fn shape_rows(&mut self, ui: &mut egui::Ui, key: &str, indent: &str, shape: &ZoneShape) {
        let (k, l) = (|f: &str| format!("{key}.{f}"), |t: &str| format!("{indent}{t}"));
        match *shape {
            ZoneShape::Sphere { centre, radius } => {
                self.vec3(ui, &k("centre"), &l("Centre"), centre, "m", Dim::LENGTH);
                self.num(ui, &k("radius"), &l("Radius"), radius, "m", Dim::LENGTH);
            }
            ZoneShape::Box { min, max } => {
                self.vec3(ui, &k("min"), &l("From corner"), min, "m", Dim::LENGTH);
                self.vec3(ui, &k("max"), &l("To corner"), max, "m", Dim::LENGTH);
            }
            ZoneShape::TurnedBox { centre, size, turn } => {
                self.vec3(ui, &k("centre"), &l("Centre"), centre, "m", Dim::LENGTH);
                self.vec3(ui, &k("size"), &l("Length, width, height"), size, "m", Dim::LENGTH);
                self.plain_num(ui, &k("turn"), &l("Turned from X towards Y"), turn, "°");
            }
            ZoneShape::Cylinder { centre, axis, radius, length } => {
                self.vec3(ui, &k("centre"), &l("Centre"), centre, "m", Dim::LENGTH);
                self.vec3(ui, &k("axis"), &l("Axis direction"), axis, "", Dim::NONE);
                self.num(ui, &k("radius"), &l("Radius"), radius, "m", Dim::LENGTH);
                self.num(ui, &k("length"), &l("Length along the axis"), length, "m", Dim::LENGTH);
            }
        }
    }

    /// Physics zone `name` of region `region`.
    pub(super) fn zone(&mut self, ui: &mut egui::Ui, region: &str, name: &str) {
        let Some(z) = self.s.regions.by_name(region).and_then(|r| r.zones.by_name(name)).cloned() else { return };
        let shapes = SHAPES.map(|(v, l)| (v.to_string(), l.to_string(), None));
        self.grid(ui, "zone", |me, ui| {
            me.name(ui);
            text(ui, "Model", z.model.label());
            if !me.c.solver.method.is_fv() {
                on_the_lattice(ui, &z);
            }
            me.pick(ui, "shape.type", "Shape", shape_id(&z.shape), &shapes);
            me.shape_rows(ui, "shape", "", &z.shape);
            me.refine_row(ui, &z);
            let Ok(Value::Object(m)) = serde_json::to_value(&z.model) else { return };
            // porous zones and nets show some settings of their own (porous::porous_rows),
            // vegetation all of them (vegetation::vegetation_rows)
            let own = |k: &str| match z.model {
                ZoneModel::Porous(_) | ZoneModel::Net(_) => porous::OWN_KEYS.contains(&k),
                ZoneModel::Vegetation(_) => true,
                _ => false,
            };
            for (k, v) in m.iter().filter(|(k, _)| k.as_str() != "type" && !own(k) && curves::shown(&m, k) && blades::shown(&m, k)) {
                let (label, unit, dim) = setting_label(z.model.id(), k);
                let key = format!("model.{k}");
                match v {
                    Value::Number(x) => me.num_in_unit(ui, &key, &label, x.as_f64().unwrap_or(0.0), unit, dim),
                    Value::Array(a) if a.len() == 3 && a.iter().all(Value::is_number) => {
                        let v3 = [0, 1, 2].map(|i| a[i].as_f64().unwrap_or(0.0));
                        me.vec3(ui, &key, &label, v3, unit, dim)
                    }
                    Value::Bool(b) => me.check(ui, &key, &label, *b, None),
                    // a rotating zone's choices, else a propeller disk's
                    Value::String(t) => match super::rotating::setting_choices(k).filter(|_| matches!(z.model, ZoneModel::Rotating(_))).or_else(|| curves::choices(k)) {
                        Some(choices) => me.pick(ui, &key, &label, t, &choices),
                        None => text(ui, &label, t.as_str()),
                    },
                    Value::Array(rows) if curves::columns(z.model.id(), k).is_some() => {
                        me.curve_table(ui, region, name, &key, &label, rows, curves::columns(z.model.id(), k).unwrap_or_default())
                    }
                    other => text(ui, &label, other.to_string()),
                }
            }
            me.porous_rows(ui, region, &z);
            me.rotating_zone(ui, region, &z);
            me.blade_rows(ui, region, &z);
            me.vegetation_rows(ui, region, &z);
            if let Some(p) = z.problem() {
                text(ui, "", egui::RichText::new(p).color(crate::preflight::ERR));
            }
        });
    }
}

/// The `zone.set` command that sets `key` ("shape.type", "shape.<field>", "model.<setting>",
/// "refine", "refine.size") of zone `name` of region `region` to `new`.
pub(super) fn zone_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    if key.starts_with("rotor.") {
        return super::rotating::rotor_edit(s, region, name, key);
    }
    let z = s.regions.by_name(region)?.zones.by_name(name)?;
    let mut j = serde_json::to_value(z).ok()?;
    j.as_object_mut()?.remove("provenance");
    if key == "shape.type" {
        j["shape"] = serde_json::to_value(reshaped(&z.shape, new.as_str()?)?).ok()?;
    } else if let Some(k) = key.strip_prefix("shape.") {
        j["shape"].get(k)?;
        j["shape"][k] = new;
    } else if key == "refine" || key.starts_with("refine.") {
        refine::edit(&mut j, key, new)?;
    } else if let Some(m) = porous::model_edit(&j["model"], key, &new) {
        j["model"] = m;
    } else if let Some(m) = blades::model_edit(&j["model"], key, &new) {
        j["model"] = m;
    } else if let Some(m) = vegetation::model_edit(&j["model"], key, &new) {
        j["model"] = m;
    } else if let Some(k) = key.strip_prefix("model.") {
        j["model"].get(k)?;
        j["model"][k] = new;
    } else {
        return None;
    }
    Some(("zone.set", json!({ "region": region, "zone": j })))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::zones::{ActuatorDisk, PhysicsZone, ZoneModel};

    /// In a lattice run a zone that the solver leaves out says so and a tree says what its leaves do; in the finite
    /// volumes neither does.
    #[test]
    fn a_zone_says_what_the_lattice_leaves_out_of_it() {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut c = fluidcraft::case::Case { setup: fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air), ..Default::default() };
        let region = c.setup.regions.0[0].name.clone();
        let shape = json!({"type": "cylinder", "centre": [0, 0, 5], "axis": [0, 0, 1], "radius": 2, "length": 4});
        for (name, model) in [("Tree", json!({"type": "vegetation", "plant": "tree"})), ("Cage", json!({"type": "net", "twine_diameter": 0.003, "bar_length": 0.025})), ("Fan", json!({"type": "fan", "curve": [{"flow": 0, "pressure_rise": 50}]}))] {
            c.setup.regions.0[0].zones.add(serde_json::from_value(json!({"name": name, "shape": shape, "model": model})).unwrap());
        }
        let ctx = egui::Context::default();
        let panel = |c: &fluidcraft::case::Case, name: &str| {
            let n = crate::setuptree::SetupNode::Zone(region.clone(), name.into());
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(420.0, 3000.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| {
                crate::setupprops::show(ui, c, None, &n);
            });
            let said = crate::setupprops::tests::painted_text(&std::mem::take(&mut out.shapes)).join(" ").replace('\n', " ");
            out.drop_without_applying_deltas();
            (said.contains("solver leaves this zone out"), said.contains("the turbulence constants are not used"))
        };
        c.solver.method = serde_json::from_value(json!({"method": "lbm", "collision": "cumulant"})).unwrap();
        assert_eq!(["Tree", "Cage", "Fan"].map(|z| panel(&c, z)), [(false, true), (true, false), (false, false)]);
        c.solver.method = serde_json::from_value(json!({"method": "fv_rans"})).unwrap();
        assert_eq!(["Tree", "Cage", "Fan"].map(|z| panel(&c, z)), [(false, false); 3]);
    }

    #[test]
    fn zone_settings_become_zone_set_commands() {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut s = fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let r = s.regions.0[0].name.clone();
        s.regions.0[0].zones.add(PhysicsZone {
            name: "Prop".into(),
            shape: ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.5, length: 0.05 },
            model: ZoneModel::ActuatorDisk(ActuatorDisk { thrust: 10.0, torque: 1.0, hub_radius: 0.05, ..Default::default() }),
            refine: Default::default(),
            provenance: Default::default(),
        });
        let (id, p) = zone_edit(&s, &r, "Prop", "model.thrust", json!(20.0)).unwrap();
        assert_eq!(id, "zone.set");
        assert_eq!(p["zone"]["model"]["thrust"], 20.0);
        let (_, p) = zone_edit(&s, &r, "Prop", "shape.radius", json!(0.7)).unwrap();
        assert_eq!(p["zone"]["shape"]["radius"], 0.7);
        let (_, p) = zone_edit(&s, &r, "Prop", "shape.type", json!("box")).unwrap();
        assert_eq!(p["zone"]["shape"]["type"], "box");
        assert!(zone_edit(&s, &r, "Prop", "model.nothing", json!(1.0)).is_none());
        let e: fluidcraft_case::setup::SetupEdit = serde_json::from_value(json!({"command": "zone.set", "region": r, "zone": p["zone"]})).unwrap();
        s.apply(e).unwrap();
        assert!(matches!(s.regions.0[0].zones.by_name("Prop").unwrap().shape, ZoneShape::Box { .. }));
        // a hedge along a street at a slant: a turned box in the same place, then its angle
        for (key, new) in [("shape.type", json!("turned_box")), ("shape.turn", json!(30.0))] {
            let (_, p) = zone_edit(&s, &r, "Prop", key, new).unwrap();
            let e: fluidcraft_case::setup::SetupEdit = serde_json::from_value(json!({"command": "zone.set", "region": r, "zone": p["zone"]})).unwrap();
            s.apply(e).unwrap();
        }
        let shape = &s.regions.0[0].zones.by_name("Prop").unwrap().shape;
        assert!(matches!(shape, ZoneShape::TurnedBox { centre: [0.0, 0.0, 0.0], turn: 30.0, .. }), "{shape:?}");
        assert_eq!((shape_id(shape), reshaped(shape, "turned_box").unwrap()), ("turned_box", shape.clone()));
    }
}
