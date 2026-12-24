// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a physics' fires: each fire's heat release rate (constant, a t-squared growth
//! class up to its peak, or a table), its fuel (a preset whose heat of combustion and soot and
//! CO yields you can override one by one), its radiative fraction and where it burns (a box,
//! cylinder or ball of cells, or a burner on a wall boundary), with a button that adds a fire
//! and one that adds temperature and visibility scenes through it. Each change is a `fire.set`
//! or `fire.remove` command (the scenes: `scene.add`).

use super::{text, Panel, SET};
use crate::tree::Command;
use eframe::egui;
use fluidcraft_case::fire::{fuel_preset, Fire, FireShape, Fuel, Growth, HrrCurve, FUELS};
use fluidcraft_case::setup::{BoundaryKind, Continuum, Setup};
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// kW/s²: the growth coefficient α of a t-squared fire.
const GROWTH: Dim = Dim([2, 1, -5, 0, 0, 0]);

/// The fields of a fire, as the last part of its keys (`fire.<name>.<field>`); longer ones
/// first where one ends another.
const FIRE_FIELDS: [&str; 26] = [
    "remove",
    "hrr.type",
    "hrr.hrr",
    "hrr.peak",
    "hrr.growth",
    "hrr.alpha.reset",
    "hrr.alpha",
    "hrr.start",
    "hrr.points",
    "fuel.heat_of_combustion.reset",
    "fuel.heat_of_combustion",
    "fuel.soot_yield.reset",
    "fuel.soot_yield",
    "fuel.co_yield.reset",
    "fuel.co_yield",
    "fuel",
    "radiative_fraction.reset",
    "radiative_fraction",
    "shape.type",
    "shape.min",
    "shape.max",
    "shape.centre",
    "shape.radius",
    "shape.axis",
    "shape.length",
    "shape.boundary",
];

/// `k` split into the fire's name and the field at its end (names may hold dots).
fn split(k: &str) -> Option<(&str, &'static str)> {
    FIRE_FIELDS.iter().chain(["shape.flame_height"].iter()).find_map(|f| Some((k.strip_suffix(f)?.strip_suffix('.')?, *f)))
}

/// Whether `key` of a physics' panel belongs to the fire panel.
pub(super) fn is_fire_key(key: &str) -> bool {
    key.starts_with("fire.")
}

/// A fire to start from: a 1 MW fast t-squared fire of the C/VM2 design fuel in a box of half a
/// metre on the floor below the origin's height, named `name`.
pub(super) fn new_fire(name: &str, up: [f64; 3]) -> Fire {
    // half a metre across, from the floor (the origin) up along the vertical
    let lo: [f64; 3] = std::array::from_fn(|k| if up[k].abs() > 0.5 { 0.0 } else { -0.25 });
    let hi: [f64; 3] = std::array::from_fn(|k| if up[k].abs() > 0.5 { 0.5 * up[k].signum() } else { 0.25 });
    let (min, max) = (std::array::from_fn(|k| lo[k].min(hi[k])), std::array::from_fn(|k| lo[k].max(hi[k])));
    Fire::new(name, FireShape::Box { min, max }, HrrCurve::t_squared(Growth::Fast, 1e6))
}

/// The unit vector against gravity (z up without gravity).
fn up_of(c: &Continuum) -> [f64; 3] {
    match c.gravity {
        Some(g) if g.iter().any(|v| *v != 0.0) => {
            let n = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
            [-g[0] / n, -g[1] / n, -g[2] / n]
        }
        _ => [0.0, 0.0, 1.0],
    }
}

/// The text of a table of heat release rates: "t Q" pairs in s and kW, separated by ";".
fn table_text(points: &[[f64; 2]]) -> String {
    points.iter().map(|p| format!("{} {}", p[0], p[1] / 1e3)).collect::<Vec<_>>().join("; ")
}

/// Read "t Q; t Q; …" (s, kW) into (s, W) rows.
fn parse_table(t: &str) -> Result<Vec<[f64; 2]>, String> {
    let mut out = vec![];
    for row in t.split([';', '\n']).map(str::trim).filter(|r| !r.is_empty()) {
        let v: Vec<f64> =
            row.split([' ', ',', '\t']).filter(|x| !x.is_empty()).map(|x| x.parse::<f64>().map_err(|_| format!("\"{x}\" is not a number"))).collect::<Result<_, _>>()?;
        if v.len() != 2 {
            return Err(format!("\"{row}\": give a time (s) and a heat release rate (kW) per row"));
        }
        out.push([v[0], v[1] * 1e3]);
    }
    if out.is_empty() {
        return Err("give at least one row: a time (s) and a heat release rate (kW)".into());
    }
    if out.windows(2).any(|w| w[1][0] <= w[0][0]) {
        return Err("the times must rise from row to row".into());
    }
    Ok(out)
}

/// The command for a change of the fire panel of physics `c`: `fire.add`, and for fire `<name>`
/// `fire.<name>.remove`, `.hrr.type` (constant, t_squared, table: the peak stays),
/// `.hrr.hrr`, `.hrr.peak` (W), `.hrr.growth` (slow, medium, fast, ultra_fast), `.hrr.alpha`
/// (W/s², yours) and `.hrr.alpha.reset`, `.hrr.start` (s), `.hrr.points` ([[s, W], …]),
/// `.fuel` (a preset: its values again), `.fuel.<value>` (heat_of_combustion J/kg, soot_yield,
/// co_yield: yours) and `.fuel.<value>.reset`, `.radiative_fraction` and its `.reset`,
/// `.shape.type` (box, cylinder, sphere, burner) and `.shape.<field>`.
pub(super) fn fires_edit(st: &Setup, c: &Continuum, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let physics = c.name.as_str();
    let set = |f: Value| Some(("fire.set", json!({"physics": physics, "fire": f})));
    let k = key.strip_prefix("fire.")?;
    if k == "add" {
        let name = (1..).map(|i| if i == 1 { "Fire".to_string() } else { format!("Fire {i}") }).find(|n| !c.fires.iter().any(|f| &f.name == n))?;
        return set(serde_json::to_value(new_fire(&name, up_of(c))).ok()?);
    }
    let (name, field) = split(k)?;
    let f = c.fires.iter().find(|f| f.name == name)?;
    if field == "remove" {
        return Some(("fire.remove", json!({"physics": physics, "name": name})));
    }
    let mut j = serde_json::to_value(f).ok()?;
    match field {
        "hrr.type" => {
            let peak = f.hrr.peak();
            let curve = match new.as_str()? {
                "constant" => HrrCurve::Constant { hrr: peak },
                "t_squared" => HrrCurve::t_squared(Growth::default(), peak),
                "table" => HrrCurve::Table { points: vec![[0.0, 0.0], [f.hrr.time_to_peak().max(60.0), peak]] },
                _ => return None,
            };
            j["hrr"] = serde_json::to_value(curve).ok()?;
        }
        "hrr.growth" => {
            j["hrr"].get("growth")?;
            j["hrr"]["growth"] = new;
        }
        "hrr.alpha.reset" => {
            let HrrCurve::TSquared { growth, peak, .. } = &f.hrr else { return None };
            j["hrr"]["alpha"] = serde_json::to_value(HrrCurve::t_squared(*growth, *peak)).ok()?["alpha"].take();
        }
        // a bare number is a value of the user's
        "hrr.alpha" => {
            j["hrr"].get("alpha")?;
            j["hrr"]["alpha"] = json!(new.as_f64()?);
        }
        "hrr.hrr" | "hrr.peak" | "hrr.start" | "hrr.points" => {
            let h = field.strip_prefix("hrr.")?;
            j["hrr"].get(h)?;
            j["hrr"][h] = new;
        }
        "fuel" => {
            let id = new.as_str()?;
            fuel_preset(id)?;
            j["fuel"] = serde_json::to_value(Fuel::preset(id)).ok()?;
        }
        "fuel.heat_of_combustion" | "fuel.soot_yield" | "fuel.co_yield" => {
            let v = field.strip_prefix("fuel.")?;
            j["fuel"][v] = json!(new.as_f64()?);
        }
        "fuel.heat_of_combustion.reset" | "fuel.soot_yield.reset" | "fuel.co_yield.reset" => {
            let v = field.strip_prefix("fuel.")?.strip_suffix(".reset")?;
            fuel_preset(&f.fuel.preset)?;
            j["fuel"][v] = serde_json::to_value(Fuel::preset(&f.fuel.preset)).ok()?[v].take();
        }
        "radiative_fraction" => j["radiative_fraction"] = json!(new.as_f64()?),
        "radiative_fraction.reset" => {
            j["radiative_fraction"] = serde_json::to_value(Fire::new(name, f.shape.clone(), f.hrr.clone())).ok()?["radiative_fraction"].take();
        }
        "shape.type" => {
            let shape = reshaped(&f.shape, new.as_str()?, c, &wall_boundaries(st, c))?;
            j["shape"] = serde_json::to_value(shape).ok()?;
        }
        "shape.flame_height" => j["shape"]["flame_height"] = if new.as_f64().is_some_and(|v| v > 0.0) { new } else { Value::Null },
        s => {
            let s = s.strip_prefix("shape.")?;
            j["shape"].get(s)?;
            j["shape"][s] = new;
        }
    }
    set(j)
}

/// Shape `shape` turned into type `to` (box, cylinder, sphere, burner), keeping its place and
/// size where it can.
fn reshaped(shape: &FireShape, to: &str, c: &Continuum, walls: &[String]) -> Option<FireShape> {
    let up = up_of(c);
    let (centre, half) = match shape.zone() {
        Some(z) => {
            let (lo, hi) = z.bounds();
            let centre: [f64; 3] = std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]));
            (centre, (0..3).map(|k| 0.5 * (hi[k] - lo[k])).fold(0.0, f64::max).max(0.05))
        }
        None => ([0.0; 3], 0.25),
    };
    Some(match to {
        "box" => FireShape::Box { min: centre.map(|x| x - half), max: centre.map(|x| x + half) },
        "cylinder" => FireShape::Cylinder { centre, axis: up, radius: half, length: 2.0 * half },
        "sphere" => FireShape::Sphere { centre, radius: half },
        // a burner sits on a wall boundary: the floor if one is called so, else the first wall
        "burner" => {
            let floor = walls.iter().find(|w| w.to_lowercase().contains("floor")).or(walls.first());
            FireShape::Burner { boundary: floor.cloned().unwrap_or_default(), flame_height: None }
        }
        _ => return None,
    })
}

/// The wall boundaries of the regions that use physics `c`: where a burner can sit.
fn wall_boundaries(s: &Setup, c: &Continuum) -> Vec<String> {
    s.regions.iter().filter(|r| r.physics == c.name).flat_map(|r| r.boundaries.iter()).filter(|b| matches!(b.kind, BoundaryKind::Wall { .. })).map(|b| b.name.clone()).collect()
}

/// A temperature scene and a visibility scene through fire `f` of physics `c`: a vertical
/// section through the fire, and for visibility also a plane at head height (2 m above the
/// fire's base), from 0 to 30 m with the lowest visibility in the hot colours.
pub(super) fn fire_scenes(f: &Fire, c: &Continuum) -> Vec<Value> {
    let up = up_of(c);
    let (centre, base) = match f.shape.zone() {
        Some(z) => {
            let (lo, hi) = z.bounds();
            let centre: [f64; 3] = std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]));
            // the lowest point of the box around it, along the vertical
            let base: [f64; 3] = std::array::from_fn(|k| if up[k] >= 0.0 { lo[k] } else { hi[k] });
            let along = (0..3).map(|k| (base[k] - centre[k]) * up[k]).sum::<f64>();
            (centre, std::array::from_fn(|k| centre[k] + along * up[k]))
        }
        None => ([0.0; 3], [0.0; 3]),
    };
    // the vertical plane: normal along the horizontal axis that is furthest from vertical
    let axis = (0..3).min_by(|a, b| up[*a].abs().total_cmp(&up[*b].abs()).then(b.cmp(a))).unwrap_or(1);
    let mut normal = [0.0; 3];
    normal[axis] = 1.0;
    let head: [f64; 3] = std::array::from_fn(|k| base[k] + 2.0 * up[k]);
    let section = |name: &str, origin: [f64; 3], normal: [f64; 3], field: &str, scale: Value| json!({"name": name, "shape": {"type": "section", "origin": origin, "normal": normal}, "color": {"type": "field", "field": {"name": field}, "scale": scale}});
    let visibility = json!({"range": {"type": "fixed", "min": 0.0, "max": fluidcraft_case::fire::VISIBILITY_MAX}, "reversed": true});
    vec![
        json!({"name": format!("{} temperature", f.name), "type": "field", "displayers": [section("Through the fire", centre, normal, "Temperature", json!({}))]}),
        json!({"name": format!("{} visibility", f.name), "type": "field", "displayers": [
            section("Through the fire", centre, normal, "Visibility", visibility.clone()),
            section("Head height", head, up, "Visibility", visibility),
        ]}),
    ]
}

impl Panel<'_> {
    /// The fires of physics `c`.
    pub(super) fn fires(&mut self, ui: &mut egui::Ui, c: &Continuum) {
        let walls = wall_boundaries(self.s, c);
        for f in &c.fires {
            self.fire(ui, c, f, &walls);
        }
        crate::app::field(ui, "Fires");
        let why = c.free_surface().then_some("fires burn in a gas: this physics has a free surface");
        let r = ui
            .add_enabled(why.is_none(), egui::Button::new("Add a fire"))
            .on_hover_text("A source of heat and smoke with a heat release rate you give (a design fire): heat, an ideal-gas density and gravity come on with it");
        if let Some(w) = why {
            r.clone().on_disabled_hover_text(w);
        }
        if r.clicked() {
            self.change("fire.add", Value::Null);
        }
        ui.end_row();
    }

    /// One fire: its heat release rate, fuel, radiative fraction and place.
    fn fire(&mut self, ui: &mut egui::Ui, c: &Continuum, f: &Fire, walls: &[String]) {
        crate::app::field(ui, &format!("Fire \"{}\"", f.name));
        crate::app::in_row(ui, |ui| {
            if ui.small_button("Remove").clicked() {
                self.change(&format!("fire.{}.remove", f.name), Value::Null);
            }
            if ui.small_button("Add scenes").on_hover_text("Temperature and visibility scenes through the fire").clicked() {
                for scene in fire_scenes(f, c) {
                    self.out.commands.push(Command::Exec("scene.add".into(), json!({ "scene": scene })));
                }
            }
        });
        ui.end_row();
        text(ui, "   Summary", f.summary());
        let k = |x: &str| format!("fire.{}.{x}", f.name);
        let curves = [("constant", "Constant"), ("t_squared", "t-squared growth"), ("table", "Table against time")].map(|(v, l)| (v.to_string(), l.to_string(), None));
        self.pick(ui, &k("hrr.type"), "   Heat release rate", f.hrr.id(), &curves);
        match &f.hrr {
            HrrCurve::Constant { hrr } => self.num(ui, &k("hrr.hrr"), "   Heat release rate (HRR)", *hrr, "kW", Dim::POWER),
            HrrCurve::TSquared { growth, alpha, peak, start } => {
                let classes: Vec<(String, String, Option<String>)> = Growth::ALL.iter().map(|g| (g.id().to_string(), g.label().to_string(), None)).collect();
                self.pick(ui, &k("hrr.growth"), "   Growth", growth.id(), &classes);
                self.resolved(ui, &k("hrr.alpha"), "   Growth coefficient α", alpha, "kW/s²", GROWTH, "the growth class's α");
                self.num(ui, &k("hrr.peak"), "   Peak", *peak, "kW", Dim::POWER);
                self.num(ui, &k("hrr.start"), "   Starts at", *start, "s", Dim::TIME);
            }
            HrrCurve::Table { points } => {
                let label = "   Times (s) and HRR (kW)";
                crate::app::field(ui, label);
                let shown = table_text(points);
                if let Some(t) = self.text_box(ui, &k("hrr.points"), label, &shown, 220.0, "0 0; 60 100; 300 1000", &|t| parse_table(t).map(|_| ())) {
                    if let Ok(p) = parse_table(&t) {
                        self.change(&k("hrr.points"), json!(p));
                    }
                }
                ui.end_row();
            }
        }
        let fuels: Vec<(String, String, Option<String>)> = FUELS.iter().map(|p| (p.id.to_string(), p.name.to_string(), None)).collect();
        let mut fuels = fuels;
        if fuel_preset(&f.fuel.preset).is_none() {
            fuels.push((f.fuel.preset.clone(), f.fuel.label(), None));
        }
        self.pick(ui, &k("fuel"), "   Fuel", &f.fuel.preset, &fuels);
        text(ui, "      Formula", f.fuel.formula.value.to_string());
        let preset = |what: &str| format!("the {what} of {}", f.fuel.label());
        self.resolved(ui, &k("fuel.heat_of_combustion"), "      Heat of combustion", &f.fuel.heat_of_combustion, "MJ/kg", Dim::SPECIFIC_ENERGY, &preset("heat of combustion"));
        self.resolved(ui, &k("fuel.soot_yield"), "      Soot yield", &f.fuel.soot_yield, "kg/kg", Dim::NONE, &preset("soot yield"));
        self.resolved(ui, &k("fuel.co_yield"), "      CO yield", &f.fuel.co_yield, "kg/kg", Dim::NONE, &preset("CO yield"));
        self.resolved(ui, &k("radiative_fraction"), "   Radiative fraction", &f.radiative_fraction, "", Dim::NONE, "0.35, the C/VM2 design fires'");
        let shapes = [("box", "Box"), ("cylinder", "Cylinder"), ("sphere", "Ball"), ("burner", "Burner on a boundary")].map(|(v, l)| (v.to_string(), l.to_string(), None));
        self.pick(ui, &k("shape.type"), "   Where it burns", f.shape.id(), &shapes);
        match &f.shape {
            FireShape::Box { min, max } => {
                self.vec3(ui, &k("shape.min"), "   From corner", *min, "m", Dim::LENGTH);
                self.vec3(ui, &k("shape.max"), "   To corner", *max, "m", Dim::LENGTH);
            }
            FireShape::Cylinder { centre, axis, radius, length } => {
                self.vec3(ui, &k("shape.centre"), "   Centre", *centre, "m", Dim::LENGTH);
                self.vec3(ui, &k("shape.axis"), "   Axis direction", *axis, "", Dim::NONE);
                self.num(ui, &k("shape.radius"), "   Radius", *radius, "m", Dim::LENGTH);
                self.num(ui, &k("shape.length"), "   Length along the axis", *length, "m", Dim::LENGTH);
            }
            FireShape::Sphere { centre, radius } => {
                self.vec3(ui, &k("shape.centre"), "   Centre", *centre, "m", Dim::LENGTH);
                self.num(ui, &k("shape.radius"), "   Radius", *radius, "m", Dim::LENGTH);
            }
            FireShape::Burner { boundary, flame_height } => {
                let mut options: Vec<(String, String, Option<String>)> = walls.iter().map(|w| (w.clone(), w.clone(), None)).collect();
                if !boundary.is_empty() && !walls.contains(boundary) {
                    options.push((boundary.clone(), boundary.clone(), Some("not a wall of this physics' regions".into())));
                }
                self.pick(ui, &k("shape.boundary"), "   Burner boundary", boundary, &options);
                let label = "   Flame height";
                crate::app::field(ui, label);
                crate::app::in_row(ui, |ui| {
                    if let Some(v) = self.num_box(ui, &k("shape.flame_height"), label, *flame_height, "m", Dim::LENGTH, 90.0, "Heskestad's") {
                        self.change(&k("shape.flame_height"), json!(v));
                    }
                    ui.weak("m");
                    if flame_height.is_some() && ui.small_button("Heskestad's").on_hover_text("The mean flame height at the peak, L = 0.235 Q^(2/5) − 1.02 D").clicked() {
                        self.change(&k("shape.flame_height"), Value::Null);
                    }
                });
                ui.end_row();
            }
        }
        let d = fluidcraft_case::fire::characteristic_diameter_in_air(f.hrr.peak());
        text(ui, "   D* at the peak", format!("{d:.2} m: cells of {:.3} to {:.3} m resolve the plume (D*/δx 4 to 16)", d / 16.0, d / 4.0));
    }

    /// A value that is automatic until you give it (then "set by you", with a Reset).
    #[allow(clippy::too_many_arguments)]
    fn resolved(&mut self, ui: &mut egui::Ui, key: &str, label: &str, r: &fluidcraft_case::resolved::Resolved<f64>, unit: &str, dim: Dim, auto: &str) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, key, label, Some(r.value), unit, dim, 90.0, "") {
                self.change(key, json!(v));
            }
            crate::app::unit_after(ui, unit);
            let explain = r.explain(label.trim());
            if r.is_auto() && !r.locked {
                ui.weak("Auto").on_hover_text(explain);
            } else {
                ui.colored_label(SET, "set by you").on_hover_text(explain);
                if ui.small_button("Reset").on_hover_text(format!("Back to {auto}")).clicked() {
                    self.change(&format!("{key}.reset"), Value::Null);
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

    /// A wind tunnel in which to light fires.
    fn session() -> fluidcraft_api::Session {
        let mut session = fluidcraft_api::Session::default();
        let t: fluidcraft::model::TemplateInputs = serde_json::from_value(json!({"template": "wind_tunnel", "speed": 2.0})).unwrap();
        session.case = fluidcraft::case::Case::from_template(&t);
        session
    }

    fn physics(session: &fluidcraft_api::Session) -> String {
        session.case.setup.physics.get(0).unwrap().name.clone()
    }

    #[test]
    fn fire_settings_are_commands_the_api_takes() {
        let mut session = session();
        let p = physics(&session);
        let fires = SetupNode::Model(p.clone(), Model::Fires);
        // a burner goes on the floor (no wall is called so here: the first wall), then onto
        // another wall
        let walls: Vec<String> =
            session.case.setup.regions.get(0).unwrap().boundaries.iter().filter(|b| matches!(b.kind, BoundaryKind::Wall { .. })).map(|b| b.name.clone()).collect();
        let floor = walls.iter().find(|w| w.to_lowercase().contains("floor")).unwrap_or(&walls[0]).clone();
        let wall = walls.iter().find(|w| **w != floor).unwrap().clone();
        let steps: Vec<(&str, Value)> = vec![
            ("fire.add", Value::Null),
            ("fire.add", Value::Null),
            ("fire.Fire.hrr.growth", json!("ultra_fast")),
            ("fire.Fire.hrr.alpha", json!(100.0)),
            ("fire.Fire.hrr.alpha.reset", Value::Null),
            ("fire.Fire.hrr.peak", json!(2e6)),
            ("fire.Fire.hrr.start", json!(30.0)),
            ("fire.Fire.hrr.type", json!("table")),
            ("fire.Fire.hrr.points", json!([[0.0, 0.0], [60.0, 5e5], [120.0, 2e6]])),
            ("fire.Fire.hrr.type", json!("constant")),
            ("fire.Fire.hrr.hrr", json!(5e5)),
            ("fire.Fire.fuel", json!("polystyrene")),
            ("fire.Fire.fuel.soot_yield", json!(0.2)),
            ("fire.Fire.fuel.soot_yield.reset", Value::Null),
            ("fire.Fire.fuel.heat_of_combustion", json!(3e7)),
            ("fire.Fire.radiative_fraction", json!(0.3)),
            ("fire.Fire.radiative_fraction.reset", Value::Null),
            ("fire.Fire.shape.max", json!([1.0, 1.0, 1.0])),
            ("fire.Fire.shape.type", json!("cylinder")),
            ("fire.Fire.shape.radius", json!(0.4)),
            ("fire.Fire.shape.type", json!("burner")),
            ("fire.Fire.shape.boundary", json!(wall)),
            ("fire.Fire.shape.flame_height", json!(1.2)),
            ("fire.Fire.shape.flame_height", Value::Null),
            ("fire.Fire 2.remove", Value::Null),
        ];
        for (key, v) in steps {
            let before = session.case.setup.clone();
            let (id, params) = edit_for(&session.case.setup, &fires, key, v.clone()).unwrap_or_else(|| panic!("no setting {key}"));
            fluidcraft_api::execute(&mut session, id, params.clone()).unwrap_or_else(|e| panic!("{key} = {v}: {id} {params}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
            let c = session.case.setup.physics.by_name(&p).unwrap();
            let f = &c.fires[0];
            match key {
                "fire.add" => {
                    // heat, an ideal-gas density and gravity come on with the first fire
                    assert!(c.energy.is_some() && c.density.is_variable() && c.gravity.is_some());
                    assert_eq!(f.hrr.peak(), 1e6);
                }
                "fire.Fire.hrr.alpha" => assert!(matches!(&f.hrr, HrrCurve::TSquared { alpha, .. } if alpha.value == 100.0 && !alpha.is_auto())),
                "fire.Fire.hrr.alpha.reset" => {
                    assert!(matches!(&f.hrr, HrrCurve::TSquared { alpha, .. } if alpha.is_auto() && (alpha.value - Growth::UltraFast.alpha()).abs() < 1e-9))
                }
                "fire.Fire.hrr.type" if v == "table" => assert_eq!(f.hrr.peak(), 2e6, "the peak stays"),
                "fire.Fire.fuel" => assert_eq!(f.fuel.soot_yield.value, 0.164),
                "fire.Fire.fuel.soot_yield.reset" => assert!(f.fuel.soot_yield.is_auto() && f.fuel.soot_yield.value == 0.164),
                "fire.Fire.radiative_fraction.reset" => assert_eq!(f.radiative_fraction.value, 0.35),
                "fire.Fire.shape.type" if v == "burner" => assert!(matches!(&f.shape, FireShape::Burner { boundary, .. } if *boundary == floor)),
                "fire.Fire.shape.boundary" => assert!(matches!(&f.shape, FireShape::Burner { boundary, .. } if *boundary == wall)),
                _ => {}
            }
        }
        let c = session.case.setup.physics.by_name(&p).unwrap();
        assert_eq!(c.fires.len(), 1);
        // the panel's scenes are scenes the API takes
        for scene in fire_scenes(&new_fire("Sofa", up_of(c)), c) {
            fluidcraft_api::execute(&mut session, "scene.add", json!({ "scene": scene })).unwrap();
        }
        assert!(session.case.scenes.iter().any(|s| s.name == "Sofa visibility"));
    }

    #[test]
    fn the_fire_panel_draws_each_value_once() {
        let mut session = session();
        let p = physics(&session);
        for f in [
            json!({"name": "Sofa", "shape": {"type": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 0.5]}, "hrr": {"type": "t_squared", "growth": "fast", "peak": 2e6}}),
            json!({"name": "Bin.1", "shape": {"type": "cylinder", "centre": [2.0, 0.0, 0.2], "axis": [0.0, 0.0, 1.0], "radius": 0.2, "length": 0.4}, "hrr": {"type": "table", "points": [[0.0, 0.0], [60.0, 5e4]]}, "fuel": {"preset": "wood"}}),
            json!({"name": "Pool", "shape": {"type": "burner", "boundary": "Floor"}, "hrr": {"type": "constant", "hrr": 3e5}, "fuel": {"preset": "heptane", "soot_yield": 0.05}}),
        ] {
            fluidcraft_api::execute(&mut session, "fire.set", json!({"physics": p, "fire": f})).unwrap();
        }
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(340.0, 3000.0))), ..Default::default() };
        for n in [SetupNode::Model(p.clone(), Model::Fires), SetupNode::Physics(p.clone())] {
            for _ in 0..2 {
                let mut asked = None;
                let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &session.case, None, &n)));
                let shapes = std::mem::take(&mut out.shapes);
                out.drop_without_applying_deltas();
                let clash = shapes.iter().any(|c| match &c.shape {
                    egui::Shape::Text(t) => t.galley.text().contains("widget ID"),
                    egui::Shape::Vec(v) => v.iter().any(|s| matches!(s, egui::Shape::Text(t) if t.galley.text().contains("widget ID"))),
                    _ => false,
                });
                assert!(!clash, "{}: two widgets share an id", n.path());
                let asked = asked.unwrap();
                assert!(asked.commands.is_empty() && asked.errors.is_empty(), "{}: drawing asked for something", n.path());
            }
        }
        // a fire whose name holds a dot still finds its fields
        let c = session.case.setup.physics.by_name(&p).unwrap();
        let (id, j) = fires_edit(&session.case.setup, c, "fire.Bin.1.hrr.points", json!([[0.0, 0.0], [30.0, 1e5]])).unwrap();
        assert_eq!(id, "fire.set");
        assert_eq!(j["fire"]["hrr"]["points"][1][1], 1e5);
        assert_eq!(parse_table("0 0; 60 100").unwrap(), vec![[0.0, 0.0], [60.0, 1e5]]);
        assert!(parse_table("60 100; 0 0").is_err());
        assert_eq!(table_text(&[[0.0, 0.0], [60.0, 1e5]]), "0 0; 60 100");
    }
}
