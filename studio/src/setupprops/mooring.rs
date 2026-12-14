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
use fluidcraft_case::mooring::{new_line, LineType, MooringLine, Sea, CHAIN_EA, CHAIN_WEIGHT};
use fluidcraft_case::setup::Setup;
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};

/// Force per length: a spring's stiffness ("40 kN/m"), a line's weight in water ("1 kN/m").
const PER_LENGTH: Dim = Dim::FORCE_PER_LENGTH;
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
                if ui.small_button("Remove this line").clicked() {
                    me_remove(self, i);
                }
            });
        }
        ui.horizontal(|ui| {
            for (kind, label) in [(LineType::Catenary, "Add a catenary line"), (LineType::Spring, "Add a spring"), (LineType::Taut, "Add a taut line")] {
                if ui.small_button(label).clicked() {
                    self.change(&format!("add.{}", kind.key()), Value::Null);
                }
            }
        });
        ui.weak(
            "Where a new line starts: its anchor 50 m below the water (deeper for a body far below it) and four depths out along x; a catenary line is the chain of the OC4 DeepCwind platform (108.63 kg/m in water, EA 753.6 MN; Robertson et al. 2014, NREL/TP-5000-60601, table 5-1), 12 % longer than the distance between its ends; a taut line is 1 % shorter than that distance, with EA 100 MN; a spring is 10 kN/m at its rest length.",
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
            LineType::Catenary => {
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

    /// A number row without an expression button (the lines are not bound to parameters);
    /// an empty box shows `hint`, and the value can be cleared when it is optional.
    #[allow(clippy::too_many_arguments)]
    fn line_num(&mut self, ui: &mut egui::Ui, key: &str, label: &str, si: Option<f64>, unit: &str, dim: Dim, hint: &str) {
        crate::app::field(ui, label);
        ui.horizontal(|ui| {
            if let Some(v) = self.num_box(ui, key, label, si, unit, dim, 90.0, hint) {
                self.change(key, json!(v));
            }
            ui.weak(unit);
            let optional = ["weight", "diameter", "density", "mbl"].iter().any(|f| key.ends_with(&format!(".{f}")));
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
            ui.horizontal(|ui| {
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
                    .height(140.0)
                    .width(260.0)
                    .allow_scroll(false)
                    .allow_zoom(false)
                    .allow_drag(false)
                    .x_axis_label("offset [m]")
                    .y_axis_label("force [kN]")
                    .show(ui, |p| p.line(Line::new("restoring force", PlotPoints::from(pts))));
            }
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
            ui.weak(format!("Largest offset {:.2} m: {}. body.mooring_curve gives other ranges.", sum.max_offset, sum.max_offset_source));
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
            LineType::Catenary | LineType::Taut if l.ea <= 0.0 => j["ea"] = json!(if l.stiffness > 0.0 { l.stiffness * length } else { CHAIN_EA }),
            _ => {}
        }
        if kind == LineType::Catenary && l.weight.is_none() && (l.diameter.is_none() || l.density.is_none()) {
            j["weight"] = json!(CHAIN_WEIGHT);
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
    }
}
