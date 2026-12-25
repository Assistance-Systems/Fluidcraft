// SPDX-License-Identifier: AGPL-3.0-or-later
//! Properties of a body's mooring lines (the "Mooring lines" node under the body): a section
//! per line with its type, ends, length, weight, stiffness, damping and breaking load, each
//! change a `body.mooring_set`; buttons that add and remove lines (`body.mooring_add`,
//! `body.mooring_remove`); and what the lines do without a run (`body.mooring_curve`): each
//! line's pretension and length on the seabed, the offset–tension curve along x (surge), y
//! (sway) and up (heave) as a plot and a table, the mooring's stiffness and the periods of the
//! body on its lines.

use super::{text, Panel};
use eframe::egui::{self, RichText};
use fluidcraft_api::mooring::{force, summary, Summary};
use fluidcraft_case::mooring::{new_line, LineType, MooringLine, Sea, CHAIN_DIAMETER, CHAIN_EA, CHAIN_WEIGHT};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// Force per length: a spring's stiffness ("40 kN/m"), a line's weight in water ("1 kN/m").
const PER_LENGTH: Dim = Dim::FORCE_PER_LENGTH;
/// Mass per length ("113 kg/m").
const MASS_PER_LENGTH: Dim = Dim([-1, 1, 0, 0, 0, 0]);
/// Force per speed: damping ("5 kN·s/m").
const DAMPING: Dim = Dim([0, 1, -1, 0, 0, 0]);

/// The fields of a line the panel changes, as `body.mooring_set` takes them.
const FIELDS: [&str; 13] = ["type", "anchor", "fairlead", "length", "weight", "diameter", "density", "ea", "stiffness", "damping", "mbl", "tension_only", "seabed_friction"];

impl Panel<'_> {
    /// The mooring lines of body `body`.
    pub(super) fn mooring(&mut self, ui: &mut egui::Ui, body: &str) {
        let s = self.s;
        let Some(b) = s.bodies.by_name(body) else { return };
        ui.weak("Lines from an anchor fixed in the world to a fairlead on the body (in its geometry coordinates). In a free-surface run their tension pulls the body every coupling iteration, with the fluid loads.");
        ui.add_space(4.0);
        let kinds: Vec<(String, String, Option<String>)> = LineType::ALL.iter().map(|k| (k.key().to_string(), k.label().to_string(), None)).collect();
        let sea = Sea::of(s);
        for (i, l) in b.mooring.iter().enumerate() {
            let head = format!("{}  ({})", l.name, l.kind.label().to_lowercase());
            egui::CollapsingHeader::new(RichText::new(head).strong()).id_salt(self.id(&format!("{i}.line"))).default_open(i == 0).show(ui, |ui| {
                self.grid(ui, &format!("{i}.grid"), |me, ui| me.line(ui, i, l, &kinds, &sea));
                if l.kind == LineType::Dynamic {
                    self.clumps(ui, i, l);
                }
                crate::app::in_row(ui, |ui| {
                    if l.kind == LineType::Catenary && ui.small_button("Make it a dynamic line").on_hover_text("Cut it into segments with masses: it then has its own motion, drag and inertia (a lumped-mass line)").clicked() {
                        self.change(&format!("{i}.make_dynamic"), Value::Null);
                    }
                    if ui.small_button("Remove this line").clicked() {
                        me_remove(self, i);
                    }
                });
            });
        }
        crate::app::in_row(ui, |ui| {
            for (kind, label) in [(LineType::Catenary, "Add a catenary line"), (LineType::Spring, "Add a spring"), (LineType::Taut, "Add a taut line"), (LineType::Dynamic, "Add a dynamic line (lumped mass)")] {
                if ui.small_button(label).clicked() {
                    self.change(&format!("add.{}", kind.key()), Value::Null);
                }
            }
        });
        ui.weak(
            "Where a new line starts: its anchor 50 m below the water (deeper for a body far below it) and four depths out along x; a catenary line is the chain of the OC4 DeepCwind platform (108.63 kg/m in water, EA 753.6 MN; Robertson et al. 2014, NREL/TP-5000-60601, table 5-1), 12 % longer than the distance between its ends; a taut line is 1 % shorter than that distance, with EA 100 MN; a spring is 10 kN/m at its rest length; a dynamic line is that chain too, on its nominal diameter of 76.6 mm (Robertson et al. 2014, table 5-1).",
        );
        ui.add_space(6.0);
        match summary(s, b, None, 5) {
            Ok(Some(sum)) => self.offset_curve(ui, &sum),
            Ok(None) => {}
            Err(e) => {
                ui.label(RichText::new(format!("Without a run: {e}")).color(crate::preflight::ERR));
            }
        }
    }

    /// The rows of line `i`.
    fn line(&mut self, ui: &mut egui::Ui, i: usize, l: &MooringLine, kinds: &[(String, String, Option<String>)], sea: &Sea) {
        let k = |f: &str| format!("{i}.{f}");
        text(ui, "Name", l.name.as_str());
        self.pick(ui, &k("type"), "Line type", l.kind.key(), kinds);
        self.vec3(ui, &k("anchor"), "Anchor", l.anchor, "m", Dim::LENGTH);
        self.vec3(ui, &k("fairlead"), "Fairlead", l.fairlead, "m", Dim::LENGTH);
        let length = if l.kind == LineType::Spring { "Rest length" } else { "Unstretched length" };
        self.line_num(ui, &k("length"), length, Some(l.length), "m", Dim::LENGTH, "");
        match l.kind {
            LineType::Catenary | LineType::Dynamic => {
                if l.weight.is_some() || l.diameter.is_none() || l.density.is_none() {
                    self.line_num(ui, &k("weight"), "Weight in water", l.weight, "N/m", PER_LENGTH, "or diameter and density");
                }
                if l.weight.is_none() {
                    self.line_num(ui, &k("diameter"), "Line diameter", l.diameter, "m", Dim::LENGTH, "for its buoyancy");
                    self.line_num(ui, &k("density"), "Line density", l.density, "kg/m³", Dim::DENSITY, "steel 7850");
                    if let Some(w) = l.weight_in_water(sea.density, sea.g()) {
                        text(ui, "", RichText::new(format!("{w:.1} N/m in water of {:.0} kg/m³", sea.density)).weak());
                    }
                }
                self.line_num(ui, &k("ea"), "Axial stiffness EA", Some(l.ea), "MN", Dim::FORCE, "");
                self.line_num(ui, &k("seabed_friction"), "Seabed friction", Some(l.seabed_friction), "", Dim::NONE, "");
                if l.kind == LineType::Dynamic {
                    self.dynamic_rows(ui, i, l, sea);
                }
            }
            LineType::Spring => {
                self.line_num(ui, &k("stiffness"), "Spring constant", Some(l.stiffness), "N/m", PER_LENGTH, "");
                self.line_num(ui, &k("damping"), "Line damping", Some(l.damping), "N·s/m", DAMPING, "");
                self.check(ui, &k("tension_only"), "Tension only", l.tension_only, None);
            }
            LineType::Taut => {
                self.line_num(ui, &k("ea"), "Axial stiffness EA", Some(l.ea), "MN", Dim::FORCE, "");
                self.line_num(ui, &k("damping"), "Line damping", Some(l.damping), "N·s/m", DAMPING, "");
            }
        }
        self.line_num(ui, &k("mbl"), "Breaking load", l.mbl, "kN", Dim::FORCE, "none");
    }

    /// The rows of a dynamic line's own settings: each automatic value shows what it would be.
    fn dynamic_rows(&mut self, ui: &mut egui::Ui, i: usize, l: &MooringLine, sea: &Sea) {
        let k = |f: &str| format!("{i}.dynamic.{f}");
        let d = &l.dynamic;
        let r = l.resolve_dynamic(sea).ok();
        let auto = |x: Option<f64>, f: &dyn Fn(&fluidcraft_case::mooring::DynamicResolved) -> f64| -> String { x.map_or_else(|| r.as_ref().map_or("automatic".to_string(), |r| format!("{} (automatic)", num(f(r)))), |_| String::new()) };
        self.line_num(ui, &k("segments"), "Line segments", d.segments.map(|n| n as f64), "", Dim::NONE, &r.as_ref().map_or("automatic".to_string(), |r| format!("{} (automatic)", r.segments)));
        self.line_num(ui, &k("mass_per_length"), "Mass per metre", d.mass_per_length, "kg/m", MASS_PER_LENGTH, &auto(d.mass_per_length, &|r| r.mass_per_length));
        self.line_num(ui, &k("drag_normal"), "Normal drag coefficient", d.drag_normal, "", Dim::NONE, &auto(d.drag_normal, &|r| r.drag_normal));
        self.line_num(ui, &k("drag_tangential"), "Tangential drag coefficient", d.drag_tangential, "", Dim::NONE, &auto(d.drag_tangential, &|r| r.drag_tangential));
        self.line_num(ui, &k("added_mass_normal"), "Normal added-mass coefficient", d.added_mass_normal, "", Dim::NONE, &auto(d.added_mass_normal, &|r| r.added_mass_normal));
        self.line_num(ui, &k("added_mass_tangential"), "Tangential added-mass coefficient", d.added_mass_tangential, "", Dim::NONE, &auto(d.added_mass_tangential, &|r| r.added_mass_tangential));
        self.line_num(ui, &k("damping_ratio"), "Internal damping", d.damping_ratio, "of critical", Dim::NONE, &auto(d.damping_ratio, &|r| r.damping_ratio));
        self.line_num(ui, &k("seabed_stiffness"), "Seabed stiffness", d.seabed_stiffness, "Pa/m", Dim::PRESSURE_GRADIENT, &auto(d.seabed_stiffness, &|r| r.seabed_stiffness));
        self.line_num(ui, &k("seabed_damping"), "Seabed damping", d.seabed_damping, "of critical", Dim::NONE, &auto(d.seabed_damping, &|r| r.seabed_damping));
        self.line_num(ui, &k("slip_speed"), "Slip speed", d.slip_speed, "m/s", Dim::VELOCITY, &auto(d.slip_speed, &|r| r.slip_speed));
        self.vec3(ui, &k("current"), "Current on the line", d.current, "m/s", Dim::VELOCITY);
        self.check(ui, &k("settle"), "Settle the start", d.settle, None);
        if let Some(r) = &r {
            if !r.sources.is_empty() {
                let text_of = r.sources.iter().map(|(n, w)| format!("{n}: {w}")).collect::<Vec<_>>().join("\n");
                crate::app::field(ui, "");
                ui.label(RichText::new(format!("Automatic values: {}", r.sources.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join(", "))).weak()).on_hover_text(text_of);
                ui.end_row();
            }
        }
    }

    /// The clump weights and buoys of dynamic line `i`.
    fn clumps(&mut self, ui: &mut egui::Ui, i: usize, l: &MooringLine) {
        ui.add_space(2.0);
        for (j, c) in l.dynamic.clumps.iter().enumerate() {
            egui::CollapsingHeader::new(format!("Clump weight: {}", c.name)).id_salt(self.id(&format!("{i}.clump.{j}"))).default_open(true).show(ui, |ui| {
                self.grid(ui, &format!("{i}.clump.{j}.grid"), |me, ui| {
                    me.line_num(ui, &format!("{i}.clump.{j}.distance"), "Distance from the anchor", Some(c.distance), "m", Dim::LENGTH, "");
                    me.line_num(ui, &format!("{i}.clump.{j}.mass"), "Clump mass", Some(c.mass), "kg", Dim::MASS, "");
                    me.line_num(ui, &format!("{i}.clump.{j}.volume"), "Clump volume", Some(c.volume), "m³", Dim::VOLUME, "0: a dense weight");
                });
                if ui.small_button("Remove this clump").clicked() {
                    self.change(&format!("{i}.clump.{j}.remove"), Value::Null);
                }
            });
        }
        if ui.small_button("Add a clump weight or buoy").on_hover_text("A point mass with a displaced volume at a distance along the line: a clump weight (volume 0) or a buoy (a large volume)").clicked() {
            self.change(&format!("{i}.clump_add"), Value::Null);
        }
    }

    /// A number row without an expression button (the lines are not bound to parameters);
    /// an empty box shows `hint`, and the value can be cleared when it is optional.
    #[allow(clippy::too_many_arguments)]
    fn line_num(&mut self, ui: &mut egui::Ui, key: &str, label: &str, si: Option<f64>, unit: &str, dim: Dim, hint: &str) {
        crate::app::field(ui, label);
        crate::app::in_row(ui, |ui| {
            if let Some(v) = self.num_box(ui, key, label, si, unit, dim, 90.0, hint) {
                self.change(key, json!(v));
            }
            let optional = ["weight", "diameter", "density", "mbl", "segments", "mass_per_length", "drag_normal", "drag_tangential", "added_mass_normal", "added_mass_tangential", "damping_ratio", "seabed_stiffness", "seabed_damping", "slip_speed"]
                .iter()
                .any(|f| key.ends_with(&format!(".{f}")));
            if optional && si.is_some() && ui.small_button("Clear").clicked() {
                self.change(key, Value::Null);
            }
        });
        ui.end_row();
    }

    /// Each line at the start, the mooring's stiffness and periods, and the offset–tension
    /// curve as a plot and a table, along the direction picked.
    fn offset_curve(&mut self, ui: &mut egui::Ui, sum: &Summary) {
        let header = egui::CollapsingHeader::new(RichText::new("Without a run: pretension and offset curve").strong()).id_salt(self.id("curve")).default_open(true);
        let r = header.show(ui, |ui| {
            self.grid(ui, "start", |_, ui| {
                for l in &sum.lines {
                    let mut t = format!("{}: {}", l.name, force(l.pretension));
                    if let Some(share) = l.share {
                        t.push_str(&format!(" ({:.0} % of its breaking load)", 100.0 * share));
                    }
                    if l.laid > 0.0 {
                        t.push_str(&format!(", {:.1} m on the seabed", l.laid));
                    }
                    if l.slack {
                        t.push_str(", slack");
                    }
                    if l.taut {
                        t.push_str(", pulled straight");
                    }
                    text(ui, "Pretension", t);
                }
                let k = sum.stiffness;
                text(ui, "Mooring stiffness", format!("{} along x, {} along y, {} along z (kN/m)", kn(k[0][0]), kn(k[1][1]), kn(k[2][2])));
                let p = |x: Option<f64>| x.map_or("none".to_string(), |t| format!("{t:.2} s"));
                text(ui, "Periods on the lines", format!("{} along x, {} along y, {} along z", p(sum.periods[0]), p(sum.periods[1]), p(sum.periods[2])));
                text(ui, "", RichText::new("the body's mass on the lines alone: no added mass, no water plane").weak());
            });
            let id = self.id("direction");
            let mut dir: usize = ui.data(|d| d.get_temp(id)).unwrap_or(0);
            crate::app::in_row(ui, |ui| {
                crate::app::field(ui, "Offset curve");
                for (k, l) in ["surge (x)", "sway (y)", "heave (z)"].into_iter().enumerate() {
                    if ui.selectable_label(dir == k, l).clicked() {
                        dir = k;
                    }
                }
            });
            ui.data_mut(|d| d.insert_temp(id, dir));
            let curve = [&sum.surge, &sum.sway, &sum.heave][dir];
            // the restoring force along the direction moved: x, y or up (z for the usual gravity)
            let along = |f: &[f64; 3]| f[if dir == 2 { 2 } else { dir }];
            {
                use egui_plot::{Line, Plot, PlotPoints};
                let pts: Vec<[f64; 2]> = curve.iter().map(|c| [c.offset, along(&c.force) / 1e3]).collect();
                Plot::new(self.id("curve plot"))
                    .grid_spacing(crate::plotview::GRID)
                    .height(140.0)
                    .width(250.0)
                    .allow_scroll(false)
                    .allow_zoom(false)
                    .allow_drag(false)
                    .x_axis_label("offset [m]")
                    .y_axis_label("force [kN]")
                    .show(ui, |p| p.line(Line::new("restoring force", PlotPoints::from(pts))));
            }
            // a column for each line: it scrolls sideways by itself, not the panel with it
            egui::ScrollArea::horizontal().id_salt(self.id("curve scroll")).show(ui, |ui| {
                egui::Grid::new(self.id("curve table")).striped(true).spacing([10.0, 2.0]).show(ui, |ui| {
                    ui.strong("offset [m]");
                    ui.strong("force [kN]");
                    for l in &sum.lines {
                        ui.strong(format!("{} [kN]", l.name));
                    }
                    ui.end_row();
                    for c in curve.iter() {
                        ui.label(format!("{:.2}", c.offset));
                        ui.label(format!("{:.1}", along(&c.force) / 1e3));
                        for (k, t) in c.tensions.iter().enumerate() {
                            let mut s = format!("{:.1}", t / 1e3);
                            if c.slack[k] {
                                s.push_str(" slack");
                            } else if c.taut[k] {
                                s.push_str(" taut");
                            }
                            ui.label(s);
                        }
                        ui.end_row();
                    }
                });
            });
            crate::app::note(ui, RichText::new(format!("Largest offset {:.2} m: {}. body.mooring_curve gives other ranges.", sum.max_offset, sum.max_offset_source)).weak());
            {
                // the lines' shapes at the start, side on (a dynamic line's nodes lie on this curve at the start)
                use egui_plot::{Line, Plot, PlotPoints};
                ui.add_space(4.0);
                crate::app::field(ui, "Line shapes at the start");
                Plot::new(self.id("shape plot"))
                    .grid_spacing(crate::plotview::GRID)
                    .height(140.0)
                    .width(250.0)
                    .allow_scroll(false)
                    .allow_zoom(false)
                    .allow_drag(false)
                    .data_aspect(1.0)
                    .x_axis_label("distance from the anchor [m]")
                    .y_axis_label("height above it [m]")
                    .show(ui, |p| {
                        for sh in &sum.shapes {
                            p.line(Line::new(sh.name.clone(), PlotPoints::from(sh.points.clone())));
                        }
                    });
            }
            for n in &sum.notes {
                ui.label(RichText::new(n).color(crate::preflight::ERR));
            }
        });
        if let Some(t) = fluidcraft_api::glossary::lookup("Offset curve") {
            r.header_response.on_hover_text(fluidcraft_api::glossary::tooltip(t));
        }
    }
}

fn me_remove(p: &mut Panel, i: usize) {
    p.change(&format!("{i}.remove"), Value::Null);
}

/// A number as short text.
fn num(x: f64) -> String {
    if x.abs() >= 1e4 || (x != 0.0 && x.abs() < 1e-2) {
        format!("{x:.2e}")
    } else {
        format!("{x:.3}").trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// kN/m, from N/m.
fn kn(k: f64) -> String {
    format!("{:.1}", k / 1e3)
}

/// The `body.mooring_*` command for a change of `body`'s mooring panel. Keys: `add.<type>` (a
/// new line of that type), `<i>.remove`, and `<i>.<field>` for field `FIELDS` of line `i`.
/// A new type keeps what the line has and fills in what the type needs.
pub(super) fn edit(s: &Setup, body: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let b = s.bodies.by_name(body)?;
    if let Some(kind) = key.strip_prefix("add.") {
        let kind = LineType::ALL.into_iter().find(|k| k.key() == kind)?;
        return Some(("body.mooring_add", json!({"body": body, "line": new_line(s, b, kind)})));
    }
    let (i, field) = key.split_once('.')?;
    let l = b.mooring.get(i.parse().ok()?)?;
    if field == "remove" {
        return Some(("body.mooring_remove", json!({"body": body, "name": l.name})));
    }
    if field == "make_dynamic" {
        return Some(("body.mooring_make_dynamic", json!({"body": body, "line": l.name})));
    }
    if l.kind == LineType::Dynamic && field == "clump_add" {
        let n = l.dynamic.clumps.len();
        let clump = json!({"name": format!("Clump {}", n + 1), "distance": 0.5 * l.length, "mass": 1000.0, "volume": 0.0});
        return Some(("body.mooring_clump_add", json!({"body": body, "line": l.name, "clump": clump})));
    }
    if let Some(rest) = field.strip_prefix("clump.") {
        let (j, what) = rest.split_once('.')?;
        let c = l.dynamic.clumps.get(j.parse().ok()?)?;
        if what == "remove" {
            return Some(("body.mooring_clump_remove", json!({"body": body, "line": l.name, "name": c.name})));
        }
        if !["distance", "mass", "volume"].contains(&what) {
            return None;
        }
        let mut lj = serde_json::to_value(l).ok()?;
        lj["dynamic"]["clumps"][j.parse::<usize>().ok()?][what] = new;
        return Some(("body.mooring_set", json!({"body": body, "line": lj})));
    }
    if let Some(sub) = field.strip_prefix("dynamic.") {
        const DYNAMIC: [&str; 13] = ["segments", "mass_per_length", "drag_normal", "drag_tangential", "added_mass_normal", "added_mass_tangential", "damping_ratio", "seabed_stiffness", "seabed_damping", "slip_speed", "current", "settle", "internal_damping"];
        if l.kind != LineType::Dynamic || !DYNAMIC.contains(&sub) {
            return None;
        }
        let mut lj = serde_json::to_value(l).ok()?;
        // the segment count is a whole number
        let new = if sub == "segments" { new.as_f64().map_or(new.clone(), |v| json!(v.round().max(0.0) as u64)) } else { new };
        if lj.get("dynamic").is_none() {
            lj["dynamic"] = json!({});
        }
        lj["dynamic"][sub] = new;
        return Some(("body.mooring_set", json!({"body": body, "line": lj})));
    }
    if !FIELDS.contains(&field) {
        return None;
    }
    let mut j = serde_json::to_value(l).ok()?;
    j[field] = new;
    if field == "type" {
        let kind = LineType::ALL.into_iter().find(|k| Some(k.key()) == j["type"].as_str())?;
        let length = l.length.max(1e-3);
        match kind {
            LineType::Spring if l.stiffness <= 0.0 => j["stiffness"] = json!(if l.ea > 0.0 { l.ea / length } else { 1.0e4 }),
            LineType::Catenary | LineType::Taut | LineType::Dynamic if l.ea <= 0.0 => j["ea"] = json!(if l.stiffness > 0.0 { l.stiffness * length } else { CHAIN_EA }),
            _ => {}
        }
        if matches!(kind, LineType::Catenary | LineType::Dynamic) && l.weight.is_none() && (l.diameter.is_none() || l.density.is_none()) {
            j["weight"] = json!(CHAIN_WEIGHT);
        }
        if kind == LineType::Dynamic && l.diameter.is_none() {
            j["diameter"] = json!(CHAIN_DIAMETER);
        }
    }
    Some(("body.mooring_set", json!({"body": body, "line": j})))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setupprops::{edit_for, show};
    use crate::setuptree::{outline, SetupNode};

    /// The text egui painted (it paints a warning when two widgets share an id).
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

    /// A lifeboat with a line of each type, added as the tree's menu adds them.
    fn moored() -> fluidcraft_api::Session {
        let mut session = fluidcraft_api::Session::default();
        let t: fluidcraft::model::TemplateInputs = serde_json::from_value(json!({"template": "free_fall_lifeboat", "hull": "hull.stl", "scale": 1.0, "mass": 14000.0, "cg": [4.0, 0.0, 1.2], "inertia": [2e4, 1e5, 1e5], "drop_height": 32.0, "ramp_angle": 0.61, "slide_length": 6.0, "hull_length": 8.0})).unwrap();
        session.case = fluidcraft::case::Case::from_template(&t);
        let n = SetupNode::Mooring("Lifeboat".into());
        for kind in ["catenary", "spring", "taut"] {
            let (id, p) = edit(&session.case.setup, "Lifeboat", &format!("add.{kind}"), Value::Null).unwrap();
            fluidcraft_api::execute(&mut session, id, p).unwrap_or_else(|e| panic!("{kind}: {}", e.message));
        }
        assert!(outline(&session.case.setup).iter().any(|(x, _)| *x == n), "the lines show under the body");
        assert_eq!(SetupNode::from_path(&session.case.setup, "bodies/Lifeboat/mooring/Taut line"), Some(n));
        session
    }

    #[test]
    fn mooring_labels_have_glossary_entries() {
        let labels = [
            "Line type",
            "Anchor",
            "Fairlead",
            "Rest length",
            "Unstretched length",
            "Weight in water",
            "Line diameter",
            "Line density",
            "Axial stiffness EA",
            "Seabed friction",
            "Spring constant",
            "Line damping",
            "Tension only",
            "Breaking load",
            "Pretension",
            "Mooring stiffness",
            "Periods on the lines",
            "Offset curve",
        ];
        for l in labels {
            assert!(fluidcraft_api::glossary::lookup(l).is_some(), "no glossary entry for \"{l}\"");
        }
        // a mooring spring is not a spring-mounted body
        assert_eq!(fluidcraft_api::glossary::lookup("Spring constant").unwrap().term, "Spring coupling");
    }

    #[test]
    fn mooring_panel_draws_and_every_setting_is_a_command_the_api_takes() {
        let mut session = moored();
        let n = SetupNode::Mooring("Lifeboat".into());
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
        let ctx = egui::Context::default();
        let input = || egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(360.0, 3000.0))), ..Default::default() };
        for pass in 0..2 {
            let mut asked = None;
            let mut out = ctx.run_ui(input(), |ui| asked = Some(show(ui, &session.case, None, &n)));
            let text = painted(&std::mem::take(&mut out.shapes));
            out.drop_without_applying_deltas();
            assert!(!text.iter().any(|t| t.contains("widget ID")), "two widgets share an id: {text:?}");
            let asked = asked.unwrap();
            assert!(asked.commands.is_empty() && asked.errors.is_empty(), "drawing asked for something: {:?}", asked.errors);
            if pass == 1 {
                for want in [
                    "Line  (catenary line)",
                    "Spring  (spring)",
                    "Taut line  (taut line)",
                    "Line type",
                    "Anchor",
                    "Fairlead",
                    "Weight in water",
                    "Axial stiffness EA",
                    "Add a spring",
                    "Pretension",
                    "Mooring stiffness",
                    "Periods on the lines",
                    "offset [m]",
                ] {
                    assert!(text.iter().any(|t| t.contains(want)), "no \"{want}\" in {text:?}");
                }
            }
        }
        // every field of each line through the command layer, as the panel hands it over
        let settings: Vec<(&str, Value)> = vec![
            ("0.length", json!(300.0)),
            ("0.anchor", json!([150.0, 0.0, -60.0])),
            ("0.fairlead", json!([4.0, 0.0, 0.5])),
            ("0.weight", Value::Null),
            ("0.diameter", json!(0.08)),
            ("0.density", json!(7850.0)),
            ("0.ea", json!(6.0e8)),
            ("0.seabed_friction", json!(0.5)),
            ("0.mbl", json!(6.0e6)),
            ("1.stiffness", json!(2.0e4)),
            ("1.damping", json!(500.0)),
            ("1.tension_only", json!(true)),
            ("2.ea", json!(2.0e8)),
            ("2.type", json!("spring")),
            ("2.type", json!("catenary")),
            ("1.remove", Value::Null),
        ];
        for (key, v) in settings {
            let before = session.case.setup.clone();
            let (id, p) = edit_for(&session.case.setup, &n, key, v.clone()).unwrap_or_else(|| panic!("no setting {key}"));
            fluidcraft_api::execute(&mut session, id, p.clone()).unwrap_or_else(|e| panic!("{key} = {v}: {id} {p}: {}", e.message));
            assert_ne!(session.case.setup, before, "{key} = {v} changed nothing");
        }
        let b = session.case.setup.bodies.by_name("Lifeboat").unwrap();
        let lines: Vec<&MooringLine> = b.mooring.iter().collect();
        assert_eq!(lines.len(), 2);
        assert_eq!((lines[0].length, lines[0].weight, lines[0].diameter), (300.0, None, Some(0.08)));
        // a taut line made a catenary keeps its EA and gets a chain's weight
        assert_eq!((lines[1].kind, lines[1].ea, lines[1].weight), (LineType::Catenary, 2.0e8, Some(CHAIN_WEIGHT)));
        // the offset curve without a run, as MCP asks for it
        let r = fluidcraft_api::execute(&mut session, "body.mooring_curve", json!({"body": "Lifeboat", "max_offset": 4.0, "points": 2})).unwrap().json;
        assert_eq!(r["summary"]["surge"].as_array().unwrap().len(), 5);
        assert_eq!(r["summary"]["max_offset"], 4.0);
        assert!(edit_for(&session.case.setup, &n, "0.colour", json!(1)).is_none());
        // a problem with a line shows on the node of the lines
        let (id, p) = edit_for(&session.case.setup, &n, "0.anchor", json!([150.0, 0.0, 20.0])).unwrap();
        fluidcraft_api::execute(&mut session, id, p).unwrap();
        let issues = session.case.issues();
        let i = issues.iter().find(|i| i.rule == "mooring.anchor_above_water").expect("an anchor above the water is a problem");
        let at = crate::tree::NodeId::Setup(n.clone());
        assert_eq!(crate::setuptree::node_of(&session.case, &i.node.0), Some(at.clone()));
        assert!(crate::tree::issues_at(&issues, &at).iter().any(|x| x.message == i.message));
        // a dynamic line with a number of its own where there is no unit: "Clear" stands after it
        for (key, v) in [("0.make_dynamic", Value::Null), ("0.dynamic.segments", json!(20))] {
            let (id, p) = edit_for(&session.case.setup, &n, key, v).unwrap();
            fluidcraft_api::execute(&mut session, id, p).unwrap_or_else(|e| panic!("{key}: {}", e.message));
        }
        crate::setupprops::tests::nothing_is_cut_off(&session.case);
    }
}
