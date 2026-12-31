// SPDX-License-Identifier: AGPL-3.0-or-later
//! Several nodes of the tree selected together (STAR-CCM+: multi-selection; Fluent: Multi
//! Edit). Ctrl+click adds a node or takes it away, Shift+click picks the nodes of one folder from
//! the last node clicked to this one, Ctrl+A every node of the selected node's folder, Esc the
//! selected node alone again. Their menu is the selection's: Delete, Duplicate, Copy, a
//! boundary's Type and what else applies to all of them, each one step
//! ([`fluidcraft_api::nodeactions::actions_of`]). The status bar says what they are ("3
//! boundaries selected"), and the properties panel shows the settings they share ([`fields`]):
//! a value typed there goes to all of them as one step (`case.batch`), which one Undo takes back.

use crate::quantity::{Num, Typed};
use crate::tree::{Command, NodeId};
use eframe::egui;
use fluidcraft_api::selection::Field;
use fluidcraft_case::units::Dim;
use serde_json::{json, Value};
use std::cell::RefCell;

thread_local! {
    /// The nodes selected together, as the tree is drawn: empty when one node is.
    static SELECTION: RefCell<Vec<NodeId>> = const { RefCell::new(Vec::new()) };
}

/// Tell the tree which nodes are selected together (none or one: the plain selection).
pub fn set(nodes: &[NodeId]) {
    SELECTION.with(|s| *s.borrow_mut() = if nodes.len() > 1 { nodes.to_vec() } else { vec![] });
}

/// Whether `n` is one of several nodes selected together (drawn selected).
pub fn has(n: &NodeId) -> bool {
    SELECTION.with(|s| s.borrow().contains(n))
}

/// The nodes selected together, when `n` is one of them: the menu of `n` is theirs.
pub fn with(n: &NodeId) -> Option<Vec<NodeId>> {
    SELECTION.with(|s| {
        let s = s.borrow();
        s.contains(n).then(|| s.clone())
    })
}

/// The folder a node is listed in, for picking several of one folder (Shift+click, Ctrl+A):
/// the reports, the boundaries of one region, the parts. `None` for a node that is one of a
/// kind (the solver, a physics model, a boundary's wave damping), which is selected alone.
pub fn folder(n: &NodeId) -> Option<String> {
    use crate::setuptree::SetupNode as S;
    Some(match n {
        NodeId::Obj(k, _) => format!("{k:?}"),
        NodeId::TunnelPart(_) => "tunnel parts".into(),
        NodeId::MeshControl(m, _) => format!("controls of {m}"),
        NodeId::Displayer(s, _) => format!("displayers of {s}"),
        NodeId::Setup(s) => match s {
            S::Part(_) => "parts".into(),
            S::Material(_) => "materials".into(),
            S::Physics(_) => "physics".into(),
            S::Region(_) => "regions".into(),
            S::Boundary(r, _) => format!("boundaries of {r}"),
            S::Zone(r, _) => format!("zones of {r}"),
            S::Periodic(r, _) => format!("periodic pairs of {r}"),
            S::Interface(r, _) => format!("interfaces of {r}"),
            S::Body(_) => "bodies".into(),
            S::Panels(_) => "panels".into(),
            S::Frame(_) => "frames".into(),
            S::Solid(_) => "solids".into(),
            S::Fsi(_) => "fsi".into(),
            S::Injector(_) => "injectors".into(),
            S::AcousticSource(_) => "noise sources".into(),
            S::Receiver(_) => "receivers".into(),
            _ => return None,
        },
        _ => return None,
    })
}

/// What a click on tree node `node` asks for, by the keys held: Ctrl adds it to the selection or
/// takes it away, Shift picks the nodes from the last one clicked, else it is selected alone. A
/// right-click (`secondary`) on a node of the selection keeps the selection, whose menu it opens.
pub fn click(ui: &egui::Ui, node: NodeId, secondary: bool) -> Option<Command> {
    if secondary {
        return (!has(&node)).then_some(Command::Select(node));
    }
    let m = ui.input(|i| i.modifiers);
    let several = folder(&node).is_some();
    Some(match (m.command, m.shift) {
        (true, false) if several => Command::SelectToggle(node),
        (false, true) if several => Command::SelectRange(node),
        _ => Command::Select(node),
    })
}

/// The nodes from `anchor` to `to` in the order the tree drew them (`rows`), those of `to`'s
/// folder; `None` when one of them is not drawn or they are in different folders.
pub fn range(rows: &[NodeId], anchor: &NodeId, to: &NodeId) -> Option<Vec<NodeId>> {
    let f = folder(to)?;
    if folder(anchor).as_ref() != Some(&f) {
        return None;
    }
    let (a, b) = (rows.iter().position(|n| n == anchor)?, rows.iter().position(|n| n == to)?);
    let (lo, hi) = (a.min(b), a.max(b));
    let mut v: Vec<NodeId> = vec![];
    for n in rows[lo..=hi].iter().filter(|n| folder(n).as_ref() == Some(&f)) {
        if !v.contains(n) {
            v.push(n.clone());
        }
    }
    Some(v)
}

/// Every node the tree drew (`rows`) in the folder of `n`.
pub fn all_in_folder(rows: &[NodeId], n: &NodeId) -> Vec<NodeId> {
    let Some(f) = folder(n) else { return vec![] };
    let mut v: Vec<NodeId> = vec![];
    for x in rows.iter().filter(|x| folder(x).as_ref() == Some(&f)) {
        if !v.contains(x) {
            v.push(x.clone());
        }
    }
    v
}

/// The unit a setting is shown and typed in, by its name ("speed": m/s); a plain number when
/// its name says nothing.
fn unit_of(field: &str) -> (&'static str, Dim) {
    match field {
        "speed" | "velocity" | "reference_speed" | "speed_of_sound" => ("m/s", Dim::VELOCITY),
        "pressure" | "vapour_pressure" | "reference_pressure" => ("Pa", Dim::PRESSURE),
        "temperature" => ("K", Dim::TEMPERATURE),
        "heat_flux" => ("W/m²", Dim::HEAT_FLUX),
        "density" => ("kg/m³", Dim::DENSITY),
        "mass" => ("kg", Dim::MASS),
        "seconds" | "time_step" | "dt" => ("s", Dim::TIME),
        f => match fluidcraft_api::values::field_dim(f) {
            Some(d) if d == Dim::LENGTH => ("m", d),
            Some(d) if d == Dim::AREA => ("m²", d),
            Some(d) if d == Dim::TIME => ("s", d),
            Some(d) if d == Dim::VELOCITY => ("m/s", d),
            Some(d) if d == Dim::VOLUME_FLOW => ("m³/s", d),
            Some(d) if d == Dim::MASS_FLOW => ("kg/s", d),
            Some(d) if d == Dim::PRESSURE => ("Pa", d),
            _ => ("", Dim::NONE),
        },
    }
}

/// A setting's name as a label: "reference length", "direction X".
pub fn name_of(f: &Field) -> String {
    let name = f.field.replace('_', " ");
    match f.component {
        Some(c) => format!("{name} {}", ["X", "Y", "Z"].get(c).copied().unwrap_or("?")),
        None => name,
    }
}

/// What "varies" says: how many values the selected objects have, and which (the first few).
fn varies(f: &Field) -> String {
    let mut seen: Vec<String> = vec![];
    for v in &f.values {
        let t = match v {
            Value::String(s) => s.clone(),
            v => v.to_string(),
        };
        if !seen.contains(&t) {
            seen.push(t);
        }
    }
    let shown: Vec<&str> = seen.iter().take(5).map(String::as_str).collect();
    let more = if seen.len() > 5 { ", …" } else { "" };
    format!("varies ({} values: {}{more})", f.distinct(), shown.join(", "))
}

/// A value typed for `f`, as its objects hold it: a whole number where they all hold one.
fn typed_value(f: &Field, si: f64) -> Value {
    let whole = f.values.iter().all(|v| v.is_i64() || v.is_u64());
    match whole {
        true if si >= 0.0 => json!(si.round() as u64),
        true => json!(si.round() as i64),
        false => json!(si),
    }
}

/// An edit of a shared setting: its key (JSON pointer), its name, the value for all of them
/// and the unit it was typed in (for its words).
#[derive(Clone, Debug, PartialEq)]
pub struct Edit {
    pub key: String,
    pub field: String,
    pub value: Value,
    pub unit: &'static str,
}

/// The rows of the settings `fields` the selected objects share (field `id` keeps what is being
/// typed): a number in its unit, a switch, or a word (shown only). A setting whose values differ
/// is empty, with "varies (3 values: …)" on hover; what is typed there goes to all of them.
/// Returns the setting edited, if any.
pub fn fields(ui: &mut egui::Ui, id: egui::Id, fields: &[Field]) -> Option<Edit> {
    let mut out = None;
    let wide = ui.clip_rect().width();
    egui::Grid::new(id.with("grid")).num_columns(2).max_col_width(wide).striped(true).spacing([12.0, 6.0]).show(ui, |ui| {
        for f in fields {
            let label = name_of(f);
            crate::app::field(ui, &label);
            let same = f.same();
            let hover = if same.is_some() { None } else { Some(varies(f)) };
            let r = ui.scope(|ui| match f.values.first() {
                Some(Value::Number(_)) => {
                    let (unit, dim) = unit_of(&f.field);
                    let whole = f.values.iter().all(|v| v.is_i64() || v.is_u64());
                    let mut num = Num::new(id.with(&f.key), same.and_then(Value::as_f64), unit, dim).hint(if same.is_some() { "" } else { "varies" });
                    if whole {
                        num = num.whole();
                    }
                    match num.show(ui).typed {
                        Some(Typed::Value(v)) => out = Some(Edit { key: f.key.clone(), field: label.clone(), value: typed_value(f, v), unit }),
                        Some(_) => out = None,
                        None => {}
                    }
                }
                Some(Value::Bool(_)) => {
                    let mut on = same.and_then(Value::as_bool).unwrap_or(false);
                    let c = egui::Checkbox::new(&mut on, "").indeterminate(same.is_none());
                    if ui.add(c).clicked() {
                        // a click on a mixed switch turns it on for all of them
                        let v = if same.is_none() { true } else { on };
                        out = Some(Edit { key: f.key.clone(), field: label.clone(), value: json!(v), unit: "" });
                    }
                }
                _ => {
                    let text = same.and_then(Value::as_str).map(str::to_string).unwrap_or_else(|| "varies".into());
                    ui.weak(text).on_hover_text("Set it on each object on its own");
                }
            });
            if let Some(h) = hover {
                r.response.on_hover_text(h);
            }
            ui.end_row();
        }
    });
    out
}

/// The words of an edit for Undo and the journal: "set speed of 3 boundaries to 12 m/s".
pub fn label(word: &str, e: &Edit) -> String {
    let v = match &e.value {
        Value::Number(n) => {
            let shown = crate::quantity::show_in(n.as_f64().unwrap_or(0.0), e.unit);
            if e.unit.is_empty() {
                shown
            } else {
                format!("{shown} {}", e.unit)
            }
        }
        Value::Bool(true) => "on".into(),
        Value::Bool(false) => "off".into(),
        Value::String(s) => s.clone(),
        v => v.to_string(),
    };
    format!("set {} of {word} to {v}", e.field)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setuptree::SetupNode;
    use fluidcraft::case::Kind;

    fn boundary(r: &str, b: &str) -> NodeId {
        NodeId::Setup(SetupNode::Boundary(r.into(), b.into()))
    }

    /// Shift+click picks the nodes of one folder between the two; Ctrl+A all of the folder's.
    #[test]
    fn ranges_stay_in_one_folder() {
        let rows = vec![
            NodeId::obj(Kind::Report, "A"),
            NodeId::obj(Kind::Report, "B"),
            boundary("Tunnel", "Inlet"),
            NodeId::obj(Kind::Report, "C"),
            boundary("Tunnel", "Outlet"),
            boundary("Sea", "Bottom"),
            boundary("Tunnel", "Sides"),
        ];
        assert_eq!(range(&rows, &rows[6], &rows[2]), Some(vec![boundary("Tunnel", "Inlet"), boundary("Tunnel", "Outlet"), boundary("Tunnel", "Sides")]));
        assert_eq!(range(&rows, &rows[0], &rows[3]).map(|v| v.len()), Some(3));
        assert_eq!(range(&rows, &rows[0], &rows[2]), None, "a report and a boundary are of two folders");
        assert_eq!(range(&rows, &boundary("Sea", "Bottom"), &rows[2]), None, "boundaries of two regions");
        assert_eq!(all_in_folder(&rows, &rows[3]).len(), 3);
        assert!(all_in_folder(&rows, &NodeId::Solver).is_empty());
        assert_eq!(folder(&NodeId::Setup(SetupNode::Damping("Tunnel".into(), "Inlet".into()))), None);
    }

    /// The selection is drawn and its menu is the selection's for the nodes in it only.
    #[test]
    fn the_tree_knows_the_selection() {
        let (a, b, c) = (NodeId::obj(Kind::Report, "A"), NodeId::obj(Kind::Report, "B"), NodeId::obj(Kind::Report, "C"));
        set(&[a.clone(), b.clone()]);
        assert!(has(&a) && has(&b) && !has(&c));
        assert_eq!(with(&b).map(|v| v.len()), Some(2));
        assert_eq!(with(&c), None);
        set(std::slice::from_ref(&a));
        assert!(!has(&a), "one node is the plain selection");
        set(&[]);
    }

    /// Click the tree's text `at` with `button` and the keys `modifiers` held: the tree's
    /// commands, and the texts painted after.
    fn click_tree(case: &fluidcraft::case::Case, at: &str, button: egui::PointerButton, modifiers: egui::Modifiers) -> (Vec<Command>, Vec<String>) {
        fn walk(s: &egui::Shape, out: &mut Vec<(String, egui::Pos2)>) {
            match s {
                egui::Shape::Text(t) => out.push((t.galley.text().to_string(), t.pos + t.galley.size() / 2.0)),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let ctx = egui::Context::default();
        let (issues, badges) = (case.issues(), Default::default());
        let (selected, mut renaming) = (NodeId::Solver, None);
        let (mut text, mut pos, mut cmds) = (vec![], None, vec![]);
        for frame in 0..6 {
            let mut input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 3000.0))), time: Some(frame as f64 * 0.05), ..Default::default() };
            if frame == 0 {
                input.events = vec![egui::Event::ModifiersChanged(modifiers)];
            }
            if let Some(p) = pos.filter(|_| (2..4).contains(&frame)) {
                let press = |pressed| egui::Event::PointerButton { pos: p, button, pressed, modifiers };
                input.events = if frame == 2 { vec![egui::Event::PointerMoved(p), press(true)] } else { vec![press(false)] };
            }
            let mut out = ctx.run_ui(input, |ui| {
                let mut st = crate::tree::TreeState { selected: &selected, renaming: &mut renaming, focus_rename: false, has_part: true, busy: false, reveal: false, issues: &issues, meshes: &badges, pass: None };
                cmds.extend(crate::tree::tree(ui, case, &mut st));
            });
            text.clear();
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
            pos = pos.or_else(|| text.iter().find(|(t, _)| t == at).map(|(_, p)| *p));
        }
        (cmds, text.into_iter().map(|(t, _)| t).collect())
    }

    /// Ctrl+click and Shift+click in the tree ask to select several; a right-click on one of
    /// them opens the selection's menu, which acts on them all.
    #[test]
    fn clicks_in_the_tree_select_several() {
        let case = fluidcraft::case::Case::default();
        let (ctrl, shift) = (egui::Modifiers::COMMAND, egui::Modifiers::SHIFT);
        let (cmds, _) = click_tree(&case, "Drag coefficient", egui::PointerButton::Primary, ctrl);
        assert!(matches!(cmds.as_slice(), [Command::SelectToggle(n)] if *n == NodeId::obj(Kind::Report, "Drag coefficient")));
        let (cmds, _) = click_tree(&case, "Lift force", egui::PointerButton::Primary, shift);
        assert!(matches!(cmds.as_slice(), [Command::SelectRange(n)] if *n == NodeId::obj(Kind::Report, "Lift force")));
        let (cmds, _) = click_tree(&case, "Lift force", egui::PointerButton::Primary, egui::Modifiers::NONE);
        assert!(matches!(cmds.as_slice(), [Command::Select(_)]));
        // two reports selected: a right-click on one keeps them and shows their menu
        set(&[NodeId::obj(Kind::Report, "Drag force"), NodeId::obj(Kind::Report, "Drag coefficient")]);
        let (cmds, text) = click_tree(&case, "Drag coefficient", egui::PointerButton::Secondary, egui::Modifiers::NONE);
        set(&[]);
        assert!(cmds.is_empty(), "the selection stays");
        for x in ["2 reports", "Rename", "Duplicate", "Delete", "Stop when converged"] {
            assert!(text.iter().any(|t| t == x), "{x} not in {text:?}");
        }
        assert!(!text.iter().any(|t| t == "Edit" || t == "New report"), "{text:?}");
    }

    /// Shared settings: numbers in their units, "varies" with the values on hover, and an
    /// edit for all of them.
    #[test]
    fn shared_settings_show_and_edit() {
        let speed = Field { key: "/speed".into(), field: "speed".into(), component: None, values: vec![json!(10.0), json!(20.0), json!(10.0)] };
        assert_eq!(varies(&speed), "varies (2 values: 10.0, 20.0)");
        assert_eq!(unit_of("speed"), ("m/s", Dim::VELOCITY));
        assert_eq!(unit_of("reference_length").0, "m");
        assert_eq!([unit_of("volume_flow_rate"), unit_of("mass_flow_rate")], [("m³/s", Dim::VOLUME_FLOW), ("kg/s", Dim::MASS_FLOW)]);
        assert_eq!(unit_of("anything").1, Dim::NONE);
        let steps = Field { key: "/steps".into(), field: "steps".into(), component: None, values: vec![json!(100), json!(200)] };
        assert_eq!(typed_value(&steps, 150.4), json!(150));
        assert_eq!(typed_value(&speed, 12.5), json!(12.5));
        let dir = Field { key: "/direction/2".into(), field: "direction".into(), component: Some(2), values: vec![json!(1.0)] };
        assert_eq!(name_of(&dir), "direction Z");
        let e = Edit { key: "/speed".into(), field: "speed".into(), value: json!(12.0), unit: "m/s" };
        assert_eq!(label("3 boundaries", &e), "set speed of 3 boundaries to 12 m/s");
        let e = Edit { key: "/slip".into(), field: "slip".into(), value: json!(false), unit: "" };
        assert_eq!(label("2 boundaries", &e), "set slip of 2 boundaries to off");
        // the rows draw without asking for anything
        let ctx = egui::Context::default();
        for _ in 0..2 {
            let out = ctx.run_ui(Default::default(), |ui| {
                assert_eq!(fields(ui, egui::Id::unique("t"), &[speed.clone(), steps.clone(), dir.clone()]), None);
            });
            out.drop_without_applying_deltas();
        }
    }
}
