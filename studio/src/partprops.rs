// SPDX-License-Identifier: AGPL-3.0-or-later
//! The properties of one of a wind tunnel's parts (`[[tunnel.parts]]`): its source (the sizes
//! of a shape, the file and unit of a triangle or STEP part, the design and parameter values of a
//! SolidCraft part), its placement, and the named surfaces it makes.
//!
//! The panel edits a copy of the part. A change runs as a command (`parts.set`) when its field
//! is let go (a drag of its unit or axis letter ends, Enter, the focus moves on), so the part is
//! made once per change (a SolidCraft design is rebuilt), the change can be undone, and an agent
//! makes the same change the same way. Numbers are typed with units ("25 mm", "15°") or as
//! expressions; the placement's may follow parameters (ƒx, `value.bind` on node
//! `geometry/parts/<name>`).

use crate::expr_input::Fx;
use crate::quantity::{in_unit, si_of, with_fx, Num, Range, Typed};
use crate::tree::Command;
use eframe::egui::{self, RichText};
use fluidcraft::case::Case;
use fluidcraft::buildings::Crop;
use fluidcraft::parts::{file_has_unit, is_step, Axis, LengthUnit, Part, PartSource, Pivot, Placement};
use fluidcraft_case::units::{range, Dim, In};
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// What the panel is editing.
#[derive(Default)]
pub struct Draft {
    /// A copy of the part, changed by the fields until a change is let go.
    part: Option<Part>,
    /// A design parameter being added: its name and value.
    new_param: (String, String),
}

/// The named surfaces each part made when the view was last built, by part name.
pub type Surfaces = BTreeMap<String, Vec<String>>;

/// One number of the part, kept in `unit` (metres, degrees, a plain factor), shown in that unit
/// after the axis letter `axis` (if any), above 0 when `positive`. With `fx`, it is field
/// `field` of the part's node and may follow an expression. Returns whether it is being edited,
/// and its new value in `unit` once handed over.
#[allow(clippy::too_many_arguments)]
fn number(ui: &mut egui::Ui, id: egui::Id, v: f64, unit: &str, dim: Dim, positive: bool, axis: Option<&str>, fx: Option<&Fx>, field: &str, out: &mut Vec<Command>) -> (bool, Option<f64>) {
    let speed = (v.abs() * 0.005).max(1e-4);
    let range = if positive { Range::above(0.0) } else { Range::ANY };
    let o = with_fx(ui, fx, field, unit, out, |values| {
        let n = Num::new(id, Some(si_of(v, unit)), unit, dim).drag(speed).range(range).follows(values).width(56.0).fit();
        match axis {
            Some(a) => n.prefix(a),
            None => n,
        }
    });
    match o {
        Some(o) => (o.editing, if let Some(Typed::Value(x)) = o.typed { Some(in_unit(x, unit)) } else { None }),
        None => (false, None),
    }
}

/// One text field. Returns (being edited, let go).
fn text(ui: &mut egui::Ui, s: &mut String, width: f32) -> (bool, bool) {
    let r = ui.add(egui::TextEdit::singleline(s).desired_width(width));
    (r.has_focus(), r.lost_focus())
}

/// The glossary word a row of the part panel is explained by, on hover and in the description
/// strip (None: the name says it).
fn word_of(k: &str) -> Option<&'static str> {
    Some(match k {
        "Size" | "Radius" | "Length" => "Part size",
        "Axis" => "Axis direction",
        "File" => "Part file",
        "Unit" => "Units",
        "Design" => "SolidCraft design",
        "Set a parameter" => "Design parameter",
        "Position" | "Rotation" | "Scale" | "Rotate" => "Placement",
        "Turn about" => "Pivot",
        _ => return None,
    })
}

fn row(ui: &mut egui::Ui, k: &str) {
    let r = ui.label(k);
    if let Some(t) = word_of(k).and_then(fluidcraft_api::glossary::lookup) {
        crate::help::explained(r, t);
    }
}

/// What the part has, in words: over more lines where the panel is too narrow for one.
fn told(ui: &mut egui::Ui, what: String) {
    ui.add(egui::Label::new(what).wrap());
}

/// Note what a number field did: whether it is being edited, and its new value under `key`
/// when it was handed over.
fn note(e: (bool, Option<f64>), key: String, values: &mut BTreeMap<String, Value>, editing: &mut bool) {
    *editing |= e.0;
    if let Some(v) = e.1 {
        values.insert(key, json!(v));
    }
}

/// The axes as `parts.set` names a value's (`size.x`), and as the panel shows them.
const AXES: [&str; 3] = ["x", "y", "z"];
const SHOWN: [&str; 3] = ["X", "Y", "Z"];

/// Draw the panel of part `name`. Returns the commands its changes make.
pub fn show(ui: &mut egui::Ui, case: &Case, name: &str, draft: &mut Draft, surfaces: &Surfaces) -> Vec<Command> {
    let mut out = vec![];
    let Some(cur) = case.tunnel.parts.iter().find(|p| p.name == name) else {
        return out;
    };
    if !matches!(&draft.part, Some(d) if d.name == cur.name) {
        draft.part = Some(cur.clone());
        draft.new_param = Default::default();
    }
    let Some(d) = draft.part.as_mut() else {
        return out;
    };
    let mut editing = false;
    // values to set by the names a study uses, or a whole new source
    let mut values: BTreeMap<String, Value> = BTreeMap::new();
    let mut new_source: Option<PartSource> = None;
    // the placement's numbers that follow parameters
    let fx = Fx::of(case, &format!("geometry/parts/{name}"));
    let id = |k: &str| egui::Id::unique(("part value", name, k));

    ui.label(RichText::new(match &cur.source {
        PartSource::Parametric { .. } => "A SolidCraft design, rebuilt by SolidCraft with these parameter values (a few seconds when one changes).",
        PartSource::Discrete { file, .. } if is_step(file) => "A STEP file, read by SolidCraft: its shape stays as it is, but it can be moved, turned and scaled.",
        PartSource::Discrete { .. } => "A triangle file: its triangles stay as they are, but it can be moved, turned and scaled.",
        PartSource::Buildings { .. } => "Buildings from a map file, in metres with the ground at z = 0. Tools > Wind comfort… runs the wind round them from every direction.",
        PartSource::Box { .. } => "A box, centred on its position.",
        PartSource::Sphere { .. } => "A sphere about its position.",
        PartSource::Cylinder { .. } => "A cylinder along an axis, centred on its position.",
    })
    .weak());
    ui.add_space(4.0);
    egui::Grid::new(("part source", name)).num_columns(2).striped(true).show(ui, |ui| {
        match (&mut d.source, &cur.source) {
            (PartSource::Box { .. }, PartSource::Box { size: was }) => {
                row(ui, "Size");
                crate::app::in_row(ui, |ui| {
                    for a in 0..3 {
                        let e = number(ui, id(&format!("size.{a}")), was[a], "m", Dim::LENGTH, true, Some(SHOWN[a]), None, "", &mut out);
                        note(e, format!("size.{}", AXES[a]), &mut values, &mut editing);
                    }
                });
                ui.end_row();
            }
            (PartSource::Sphere { .. }, PartSource::Sphere { radius: was }) => {
                row(ui, "Radius");
                crate::app::in_row(ui, |ui| {
                    let e = number(ui, id("radius"), *was, "m", Dim::LENGTH, true, None, None, "", &mut out);
                    note(e, "radius".into(), &mut values, &mut editing);
                });
                ui.end_row();
            }
            (PartSource::Cylinder { axis, .. }, PartSource::Cylinder { radius: r0, length: l0, axis: a0 }) => {
                row(ui, "Radius");
                crate::app::in_row(ui, |ui| {
                    let e = number(ui, id("radius"), *r0, "m", Dim::LENGTH, true, None, None, "", &mut out);
                    note(e, "radius".into(), &mut values, &mut editing);
                });
                ui.end_row();
                row(ui, "Length");
                crate::app::in_row(ui, |ui| {
                    let e = number(ui, id("length"), *l0, "m", Dim::LENGTH, true, None, None, "", &mut out);
                    note(e, "length".into(), &mut values, &mut editing);
                });
                ui.end_row();
                row(ui, "Axis");
                crate::app::in_row(ui, |ui| {
                    for (a, t) in [(Axis::X, "X"), (Axis::Y, "Y"), (Axis::Z, "Z")] {
                        if ui.selectable_label(*axis == a, t).clicked() && a != *a0 {
                            new_source = Some(PartSource::Cylinder { radius: *r0, length: *l0, axis: a });
                        }
                    }
                });
                ui.end_row();
            }
            (PartSource::Discrete { file, unit, solid }, PartSource::Discrete { .. }) => {
                row(ui, "File");
                crate::app::in_row(ui, |ui| {
                    let shown = file.file_name().map_or_else(|| file.display().to_string(), |n| n.to_string_lossy().into_owned());
                    ui.label(shown).on_hover_text(file.display().to_string());
                    if ui.small_button("Change…").on_hover_text("Pick another STL, 3MF or STEP file for this part").clicked() {
                        out.push(Command::PickPartFile { part: Some(cur.name.clone()), design: false });
                    }
                });
                ui.end_row();
                let own_unit = file_has_unit(file);
                row(ui, "Unit");
                ui.add_enabled_ui(!own_unit, |ui| {
                    if let Some(u) = unit_buttons(ui, *unit) {
                        new_source = Some(PartSource::Discrete { file: file.clone(), unit: u, solid: solid.clone() });
                    }
                })
                .response
                .on_disabled_hover_text("A 3MF or STEP file carries its own unit.");
                ui.end_row();
                if let Some(one) = solid {
                    row(ui, "Solid");
                    ui.label(one.as_str()).on_hover_text("The one solid of the file this part takes");
                    ui.end_row();
                }
            }
            (PartSource::Buildings { file, crop, wind_from, default_height, level_height }, PartSource::Buildings { .. }) => {
                row(ui, "Map file");
                let shown = file.file_name().map_or_else(|| file.display().to_string(), |n| n.to_string_lossy().into_owned());
                ui.label(shown).on_hover_text(file.display().to_string());
                ui.end_row();
                row(ui, "Wind from");
                told(ui, wind_from.map_or_else(|| "not turned: x is east, y north".to_string(), |b| format!("{b}° (turned to run along +X)")));
                ui.end_row();
                row(ui, "Cropped");
                told(
                    ui,
                    match crop {
                        None => "no".to_string(),
                        Some(Crop::Degrees([w, s, e, n])) => format!("{w}° to {e}° east, {s}° to {n}° north"),
                        Some(Crop::Metres([x0, y0, x1, y1])) => {
                            let m = |a: f64, b: f64| range(a, "to", b, "m", |x| x.to_string());
                            format!("{} east, {} north", m(*x0, *x1), m(*y0, *y1))
                        }
                    },
                );
                ui.end_row();
                row(ui, "Heights");
                told(ui, format!("{} a level, {} where the map says neither", In(*level_height, "m"), In(*default_height, "m")));
                ui.end_row();
            }
            (PartSource::Parametric { design, parameters, bodies }, PartSource::Parametric { parameters: was, .. }) => {
                row(ui, "Design");
                crate::app::in_row(ui, |ui| {
                    let shown = design.file_name().map_or_else(|| design.display().to_string(), |n| n.to_string_lossy().into_owned());
                    ui.label(shown).on_hover_text(design.display().to_string());
                    if ui.small_button("Change…").on_hover_text("Pick another SolidCraft design (.sc) for this part").clicked() {
                        out.push(Command::PickPartFile { part: Some(cur.name.clone()), design: true });
                    }
                });
                ui.end_row();
                if !bodies.is_empty() {
                    row(ui, "Bodies");
                    told(ui, bodies.join(", "));
                    ui.end_row();
                }
                let mut drop = None;
                for (k, expr) in parameters.iter_mut() {
                    row(ui, k);
                    crate::app::in_row(ui, |ui| {
                        let e = text(ui, expr, 140.0);
                        editing |= e.0;
                        if e.1 && !expr.trim().is_empty() && was.get(k) != Some(expr) {
                            values.insert(format!("param.{k}"), json!(expr.trim()));
                        }
                        if ui.small_button("×").on_hover_text("Use the value saved in the design").clicked() {
                            drop = Some(k.clone());
                        }
                    });
                    ui.end_row();
                }
                if let (Some(k), PartSource::Parametric { design, parameters, bodies }) = (drop, &cur.source) {
                    let mut parameters = parameters.clone();
                    parameters.remove(&k);
                    new_source = Some(PartSource::Parametric { design: design.clone(), parameters, bodies: bodies.clone() });
                }
                row(ui, "Set a parameter");
                crate::app::in_row(ui, |ui| {
                    let (n, v) = &mut draft.new_param;
                    editing |= text(ui, n, 90.0).0;
                    ui.label("=");
                    editing |= text(ui, v, 90.0).0;
                    let ok = !n.trim().is_empty() && !v.trim().is_empty();
                    if ui.add_enabled(ok, egui::Button::new("Set")).on_hover_text("A SolidCraft expression, e.g. 40 mm or 2*width; plain numbers are in millimetres and degrees").clicked() {
                        values.insert(format!("param.{}", n.trim()), json!(v.trim()));
                        *n = String::new();
                        *v = String::new();
                    }
                });
                ui.end_row();
            }
            _ => {}
        }
    });

    ui.add_space(6.0);
    ui.strong("Placement");
    // a pivot picked or a quarter turn: a new placement as a whole
    let frames: Vec<String> = case.setup.frames.iter().map(|f| f.name.clone()).collect();
    let new_placement = placement(ui, name, &cur.placement, Some(&fx), &frames, &mut out, &mut values, &mut editing);

    ui.add_space(6.0);
    let names = surfaces.get(name).map(Vec::as_slice).unwrap_or_default();
    egui::CollapsingHeader::new(format!("Named surfaces ({})", names.len())).id_salt(("part surfaces", name)).show(ui, |ui| {
        ui.label(RichText::new(format!("They keep their names when the part changes. A force or moment report can take this part ({name}/*) or some of its surfaces, with either solver.")).weak());
        for n in names.iter().take(200) {
            ui.monospace(n);
        }
        if names.len() > 200 {
            ui.weak(format!("… and {} more", names.len() - 200));
        }
    });
    ui.add_space(6.0);
    if let Some((id, p)) = crate::partsurface::feature_angle_row(ui, cur) {
        out.push(Command::Exec(id.into(), p));
    }
    ui.weak("Pick the part to see its feature curves in the Geometry view.");
    ui.add_space(6.0);
    vary(ui, &cur.name, &mut out);

    if let Some(src) = new_source {
        out.push(Command::Exec("parts.set".into(), json!({"name": cur.name, "source": src})));
    } else if let Some(pl) = new_placement {
        out.push(Command::Exec("part.set".into(), json!({"name": cur.name, "placement": placement_json(&pl)})));
    } else if !values.is_empty() {
        out.push(Command::Exec("parts.set".into(), json!({"name": cur.name, "values": values})));
    } else if !editing && *d != *cur {
        // the part changed under the panel (undo, an agent) or a change was refused
        *d = cur.clone();
    }
    out
}

/// A part's placement: its position and rotation along X, Y and Z, its scale, what it turns
/// about and the quarter turns, under a sentence that says the order they apply in. A number
/// handed over goes to `values` by the name a study uses (`translate.x`, `rotate.z`, `scale`);
/// with `fx` the numbers may follow parameters. Returns the placement as a whole when a pivot
/// was picked or a quarter turn clicked.
#[allow(clippy::too_many_arguments)]
fn placement(ui: &mut egui::Ui, name: &str, was: &Placement, fx: Option<&Fx>, frames: &[String], out: &mut Vec<Command>, values: &mut BTreeMap<String, Value>, editing: &mut bool) -> Option<Placement> {
    let id = |k: &str| egui::Id::unique(("part value", name, k));
    let mut new = None;
    ui.label(RichText::new(order_words(was.pivot)).weak());
    egui::Grid::new(("part placement", name)).num_columns(2).striped(true).show(ui, |ui| {
        // a line for each axis, so a number that follows an expression has room for it
        for (label, key, unit, dim, v) in [("Position", "translate", "m", Dim::LENGTH, was.translate), ("Rotation", "rotate", "°", Dim::ANGLE, was.rotate)] {
            row(ui, label);
            ui.vertical(|ui| {
                for a in 0..3 {
                    crate::app::in_row(ui, |ui| {
                        let e = number(ui, id(&format!("{key}.{a}")), v[a], unit, dim, false, Some(SHOWN[a]), fx, &format!("placement.{key}.{a}"), out);
                        note(e, format!("{key}.{}", AXES[a]), values, editing);
                    });
                }
            });
            ui.end_row();
        }
        row(ui, "Scale");
        crate::app::in_row(ui, |ui| {
            let e = number(ui, id("scale"), was.scale, "", Dim::NONE, true, Some("×"), fx, "placement.scale", out);
            note(e, "scale".into(), values, editing);
        });
        ui.end_row();
        row(ui, "Turn about");
        let picked = pivot_choice(ui, was);
        ui.end_row();
        row(ui, "Rotate");
        let turned = quarter_turns(ui, was);
        ui.end_row();
        // the axes the position and the rotation are along: the global ones, or a frame of the case
        let mut in_frame = None;
        if !frames.is_empty() || was.frame.is_some() {
            row(ui, "Written in frame");
            let mut chosen = was.frame.clone().unwrap_or_default();
            egui::ComboBox::from_id_salt(("part frame", name)).selected_text(if chosen.is_empty() { "Lab (global X, Y, Z)" } else { chosen.as_str() }).show_ui(ui, |ui| {
                ui.selectable_value(&mut chosen, String::new(), "Lab (global X, Y, Z)");
                for f in frames {
                    ui.selectable_value(&mut chosen, f.clone(), f);
                }
            });
            if chosen != was.frame.clone().unwrap_or_default() {
                in_frame = Some(Placement { frame: Some(chosen).filter(|c| !c.is_empty()), ..was.clone() });
            }
            ui.end_row();
        }
        new = turned.or(picked).or(in_frame);
    });
    new
}

/// The placement of the case's one STL part, which is not a part of its own yet: a change makes
/// it one (`part.set`), placed as asked.
pub fn file_part_placement(ui: &mut egui::Ui, name: &str) -> Vec<Command> {
    let (mut out, mut values, mut editing) = (vec![], BTreeMap::new(), false);
    let was = Placement::centred();
    let whole = placement(ui, name, &was, None, &[], &mut out, &mut values, &mut editing);
    if let Some(pl) = whole.or_else(|| (!values.is_empty()).then(|| with_values(&was, &values))) {
        out.push(Command::Exec("part.set".into(), json!({"name": name, "placement": placement_json(&pl)})));
    }
    vary(ui, name, &mut out);
    out
}

/// The button that opens the parameter study with a value of part `name`.
fn vary(ui: &mut egui::Ui, name: &str, out: &mut Vec<Command>) {
    ui.add_space(6.0);
    if ui
        .button("Vary in a parameter study…")
        .on_hover_text("Try several values of this part: how it is turned, how large it is, or another file in its place. A run is made with each")
        .clicked()
    {
        out.push(Command::StudyPart(name.into()));
    }
}

/// `was` with the numbers let go in the placement's fields (`translate.x`, `rotate.z`, `scale`).
fn with_values(was: &Placement, values: &BTreeMap<String, Value>) -> Placement {
    let mut p = was.clone();
    for (k, v) in values {
        let Some(x) = v.as_f64() else { continue };
        let axis = |a: &str| AXES.iter().position(|x| *x == a);
        match k.split_once('.') {
            Some(("translate", a)) => axis(a).into_iter().for_each(|i| p.translate[i] = x),
            Some(("rotate", a)) => axis(a).into_iter().for_each(|i| p.rotate[i] = x),
            _ if k == "scale" => p.scale = x,
            _ => {}
        }
    }
    p
}

/// A placement as `part.set` takes it, its pivot always said (without one it is the centre).
fn placement_json(p: &Placement) -> Value {
    json!({"translate": p.translate, "rotate": p.rotate, "scale": p.scale, "pivot": p.pivot, "frame": p.frame})
}

/// The order a placement applies in, in words, with its pivot.
pub fn order_words(pivot: Pivot) -> &'static str {
    match pivot {
        Pivot::Centre => "Scaled, then turned about X, then Y, then Z, about the part's centre; then moved.",
        Pivot::Origin => "Scaled, then turned about X, then Y, then Z, about the origin of its file or shape; then moved.",
    }
}

/// What a placement turns and scales about: the part's centre or the origin. Returns the
/// placement with the pivot picked; its numbers stay, so a part already turned or scaled moves.
fn pivot_choice(ui: &mut egui::Ui, was: &Placement) -> Option<Placement> {
    let mut picked = None;
    crate::app::in_row(ui, |ui| {
        for (p, t, tip) in [
            (Pivot::Centre, "Part centre", "Turn and scale the part about the centre of its box, as its file or shape makes it: it turns in place. A part already turned or scaled moves when you change this"),
            (Pivot::Origin, "Origin", "Turn and scale the part about 0, 0, 0 of its file or shape: a part far from it swings round. A part already turned or scaled moves when you change this"),
        ] {
            if ui.selectable_label(was.pivot == p, t).on_hover_text(tip).clicked() && was.pivot != p {
                picked = Some(Placement { pivot: p, ..was.clone() });
            }
        }
    });
    picked
}

/// A button for each unit a file's coordinates may be in (m, cm, mm, µm, in, ft), the one it is in
/// now picked: a part's STL file, an imported mesh. The unit clicked, when it is another.
pub(crate) fn unit_buttons(ui: &mut egui::Ui, now: LengthUnit) -> Option<LengthUnit> {
    let mut picked = None;
    crate::app::in_row(ui, |ui| {
        for u in LengthUnit::ALL {
            if ui.selectable_label(now == u, u.label()).clicked() && now != u {
                picked = Some(u);
            }
        }
    });
    picked
}

/// Buttons that turn a placement 90° about X, Y or Z through its pivot, after the turns it has
/// (STAR-CCM+: Transform > Rotate). Returns the placement turned.
fn quarter_turns(ui: &mut egui::Ui, was: &Placement) -> Option<Placement> {
    let mut turned = None;
    crate::app::in_row(ui, |ui| {
        for (a, t) in SHOWN.iter().enumerate() {
            let tip = format!("Turn the part 90° about {t} through its pivot, after the turns it has (right-handed: X towards Y, Y towards Z, Z towards X). The rotation numbers change to the turns that do it");
            if ui.small_button(format!("90° about {t}")).on_hover_text(tip).clicked() {
                turned = Some(was.turned(a, 90.0));
            }
        }
    });
    turned
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_row_of_the_part_panel_with_a_word_has_a_glossary_entry() {
        for k in ["Size", "Radius", "Length", "Axis", "File", "Unit", "Design", "Set a parameter", "Position", "Rotation", "Scale", "Rotate", "Turn about"] {
            let w = word_of(k).unwrap_or_else(|| panic!("{k} has no word"));
            assert!(fluidcraft_api::glossary::lookup(w).is_some(), "{k}: no glossary entry \"{w}\"");
        }
        assert_eq!(word_of("Solid"), None);
    }

    use super::*;

    /// The panel of a part shows its placement by X, Y and Z, each number in its unit; a turn
    /// that follows a parameter shows its expression and what it comes to in degrees.
    #[test]
    fn a_bound_turn_shows_its_expression_in_degrees() {
        let mut s = fluidcraft_api::Session::default();
        let mut run = |id: &str, p: serde_json::Value| fluidcraft_api::execute(&mut s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
        run("parts.add", json!({"name": "Plate", "source": {"type": "box", "size": [0.01, 0.2, 0.2]}, "placement": {"translate": [0.1, 0.0, 0.0]}}));
        run("parameter.add", json!({"name": "yaw", "value": "15 deg"}));
        run("value.bind", json!({"node": "geometry/parts/Plate", "field": "placement.rotate.2", "expression": "${yaw}"}));
        let case = s.case.clone();
        let ctx = egui::Context::default();
        let mut draft = Draft::default();
        let mut text = vec![];
        for _ in 0..2 {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(600.0, 1500.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| assert!(show(ui, &case, "Plate", &mut draft, &Surfaces::new()).is_empty(), "drawing asked for nothing"));
            text.clear();
            fn walk(s: &egui::Shape, out: &mut Vec<String>) {
                match s {
                    egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                    egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                    _ => {}
                }
            }
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
        }
        assert!(!text.iter().any(|t| t.contains("widget ID")), "{text:?}");
        assert!(text.iter().any(|t| t == "${yaw}") && text.iter().any(|t| t == "= 15°"), "{text:?}");
        assert!(text.iter().any(|t| t == "0.1") && text.iter().any(|t| t == "°") && text.iter().any(|t| t == "m"), "{text:?}");
        assert!(["X", "Y", "Z"].iter().all(|a| text.iter().any(|t| t == a)), "{text:?}");
        assert!(text.iter().any(|t| t == order_words(Pivot::Centre)), "a new part turns about its centre: {text:?}");
    }

    /// SET-14: the case's one STL part has a placement too, which places it as a whole
    /// (part.set) with its pivot said; the panel says the order it applies in and offers the
    /// pivots and the quarter turns.
    #[test]
    fn a_file_part_is_placed_as_a_whole() {
        let mut values = BTreeMap::new();
        values.insert("translate.y".to_string(), json!(0.25));
        values.insert("rotate.z".to_string(), json!(90.0));
        values.insert("scale".to_string(), json!(2.0));
        let p = with_values(&Placement::centred(), &values);
        assert_eq!(p, Placement { translate: [0.0, 0.25, 0.0], rotate: [0.0, 0.0, 90.0], scale: 2.0, ..Placement::centred() });
        assert_eq!(placement_json(&Placement::default())["pivot"], "origin", "said, else part.set takes the centre");
        let ctx = egui::Context::default();
        let mut text = vec![];
        for _ in 0..2 {
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(600.0, 800.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| assert!(file_part_placement(ui, "Part").is_empty(), "drawing asked for nothing"));
            text.clear();
            fn walk(s: &egui::Shape, out: &mut Vec<String>) {
                match s {
                    egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                    egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                    _ => {}
                }
            }
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
        }
        for t in [order_words(Pivot::Centre), "Turn about", "Part centre", "Origin", "Rotate", "90° about X", "90° about Z"] {
            assert!(text.iter().any(|x| x == t), "{t}: {text:?}");
        }
    }

    /// Every row ends in sight in the browser as it is when Studio starts, also one that follows
    /// a parameter.
    #[test]
    fn a_narrow_panel_shows_the_whole_of_every_row() {
        let mut s = fluidcraft_api::Session::default();
        let mut run = |id: &str, p: serde_json::Value| fluidcraft_api::execute(&mut s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
        run("parts.add", json!({"name": "Plate", "source": {"type": "box", "size": [0.012345, 0.2, 0.2]}, "placement": {"translate": [-123.456, 0.0, 0.0]}}));
        run("parts.add", json!({"name": "Ball", "source": {"type": "sphere", "radius": 0.5}}));
        run("parts.add", json!({"name": "Rod", "source": {"type": "cylinder", "radius": 0.5, "length": 1.0, "axis": "z"}}));
        run("parameter.add", json!({"name": "yaw", "value": "15 deg"}));
        run("value.bind", json!({"node": "geometry/parts/Plate", "field": "placement.rotate.2", "expression": "${yaw}"}));
        for part in ["Plate", "Ball", "Rod"] {
            let mut draft = Draft::default();
            let past = crate::app::past_the_edge(|ui| drop(show(ui, &s.case, part, &mut draft, &Surfaces::new())));
            assert!(past.is_empty(), "{part}: {past:#?}");
        }
        let past = crate::app::past_the_edge(|ui| drop(file_part_placement(ui, "Part")));
        assert!(past.is_empty(), "a file's part: {past:#?}");
    }
}
