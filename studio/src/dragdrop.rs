// SPDX-License-Identifier: AGPL-3.0-or-later
//! Drag and drop in the tree ([`fluidcraft_api::dragdrop`]): a report onto a plot, the Plots
//! folder or the Stopping criteria, a part or a surface of one onto a boundary, an object onto
//! another of its folder to put it there. The selected nodes go together when the node picked
//! up is one of them. While something is dragged, the row under the pointer is framed when it
//! takes it, with what the drop does beside the pointer; where it cannot go the pointer is a
//! no-drop sign with the reason. A drop is one command: one Undo takes it back, and the journal
//! records it.
//!
//! The tree's rows say where the pointer is ([`row`], [`target`]); once the tree is drawn,
//! [`finish`] works out what a drop there does, as the case is.

use crate::tree::NodeId;
use eframe::egui;
use fluidcraft::case::Case;
use fluidcraft_api::dragdrop::Drop;
use fluidcraft_api::nodeactions::State;
use std::cell::RefCell;

/// What is carried: the tree paths of the nodes picked up.
#[derive(Clone, Debug, PartialEq)]
pub struct Dragged(pub Vec<String>);

/// The row or folder under the pointer while something is carried, and what was let go on it.
#[derive(Clone, Debug)]
struct Over {
    path: String,
    layer: egui::LayerId,
    id: egui::Id,
    rect: egui::Rect,
    dropped: Option<Vec<String>>,
}

thread_local! {
    /// Where the pointer is this frame, as the tree's rows tell it.
    static OVER: RefCell<Option<Over>> = const { RefCell::new(None) };
}

/// Whether a node can be picked up: an object of the case's lists, a part.
pub fn draggable(n: &NodeId) -> bool {
    use crate::setuptree::SetupNode as S;
    matches!(n, NodeId::Obj(..) | NodeId::Part | NodeId::TunnelPart(_) | NodeId::Setup(S::Part(_)))
}

/// Tree row `r` of `node`: something to pick up when it can be (with the nodes selected
/// together, when it is one of them), and a place to drop on. Returns the row's response, which
/// senses the drag too.
pub fn row(r: egui::Response, node: &NodeId) -> egui::Response {
    let r = if draggable(node) { r.interact(egui::Sense::drag()) } else { r };
    if r.drag_started() {
        let nodes = crate::selection::with(node).unwrap_or_else(|| vec![node.clone()]);
        r.dnd_set_drag_payload(Dragged(nodes.iter().map(NodeId::path).collect()));
    }
    target(&r, &node.path());
    r
}

/// A surface of a part, as the setup tree lists it under its part: something to pick up and
/// drop on a boundary.
pub fn surface(r: &egui::Response, part: &str, surface: &str) {
    r.dnd_set_drag_payload(Dragged(vec![format!("geometry/{part}/{surface}")]));
}

/// Row or folder header `r`, at tree path `path`, as a place to drop on.
pub fn target(r: &egui::Response, path: &str) {
    if r.dnd_hover_payload::<Dragged>().is_none() {
        return;
    }
    let dropped = r.dnd_release_payload::<Dragged>().map(|d| d.0.clone());
    OVER.with(|o| *o.borrow_mut() = Some(Over { path: path.to_string(), layer: r.layer_id, id: r.id, rect: r.rect, dropped }));
}

/// Something carried over a row or folder of the tree: what a drop there does, or why it cannot
/// be dropped there.
#[derive(Clone, Debug, PartialEq)]
pub enum Carried {
    /// Held over it: the row is framed, or the pointer is a no-drop sign.
    Over(Result<Drop, String>),
    /// Let go on it: run the drop's command, or say why nothing was done.
    Dropped(Result<Drop, String>),
}

/// Once the tree is drawn: while something is carried over a row, frame the row and say what a
/// drop does beside the pointer, or show a no-drop pointer and why not. `None` when nothing is
/// carried over the tree (or over the node carried).
pub fn finish(ctx: &egui::Context, case: &Case, st: State) -> Option<Carried> {
    let over = OVER.with(|o| o.borrow_mut().take())?;
    let carried = match &over.dropped {
        Some(d) => d.clone(),
        None => egui::DragAndDrop::payload::<Dragged>(ctx)?.0.clone(),
    };
    let plan = fluidcraft_api::dragdrop::plan(case, &carried, &over.path, st)?;
    if over.dropped.is_some() {
        return Some(Carried::Dropped(plan));
    }
    let text = match &plan {
        Ok(d) => {
            let stroke = egui::Stroke::new(1.5, ctx.global_style().visuals.selection.stroke.color);
            ctx.layer_painter(over.layer).rect_stroke(over.rect.expand(1.0), 3.0, stroke, egui::StrokeKind::Outside);
            ctx.set_cursor_icon(egui::CursorIcon::Grabbing);
            d.words.clone()
        }
        Err(why) => {
            ctx.set_cursor_icon(egui::CursorIcon::NoDrop);
            why.clone()
        }
    };
    egui::Tooltip::always_open(ctx.clone(), over.layer, over.id.with("drop"), egui::PopupAnchor::Pointer).show(|ui| ui.label(text));
    Some(Carried::Over(plan))
}

/// What dropping the files held over the window does, as Studio opens them (a part file is
/// imported as a part, anything else opened as a case); `None` when no file is held.
pub fn files_hint(ctx: &egui::Context, running: bool, tunnel: bool) -> Option<String> {
    let files: Vec<std::path::PathBuf> = ctx.input(|i| i.raw.hovered_files.iter().filter_map(|f| f.path.clone()).collect());
    let lines: Vec<String> = files
        .iter()
        .map(|p| {
            let name = p.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
            let ext = p.extension().map(|e| e.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
            match ext.as_str() {
                "stl" | "3mf" | "step" | "stp" | "sc" if running => format!("{name}: stop the run to add a part"),
                "3mf" | "step" | "stp" | "sc" if !tunnel => format!("{name}: STEP, 3MF and SolidCraft parts go into a wind tunnel case"),
                "stl" | "3mf" | "step" | "stp" | "sc" => format!("Import {name} as a part"),
                _ => format!("Open {name} as a case"),
            }
        })
        .collect();
    (!lines.is_empty()).then(|| lines.join("\n"))
}

/// Show [`files_hint`] in the middle of the window while files are held over it.
pub fn show_files_hint(ctx: &egui::Context, running: bool, tunnel: bool) {
    let Some(text) = files_hint(ctx, running, tunnel) else { return };
    egui::Area::new(egui::Id::unique("dropped files")).order(egui::Order::Foreground).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).interactable(false).show(ctx, |ui| {
        egui::Frame::popup(ui.style()).show(ui, |ui| ui.label(text));
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::{tree, TreeState};
    use fluidcraft_api::Session;
    use serde_json::json;

    /// Draw the tree once with `events`; the texts painted, with where.
    fn frame(ctx: &egui::Context, case: &Case, t: f64, events: Vec<egui::Event>) -> Vec<(String, egui::Pos2)> {
        fn walk(s: &egui::Shape, out: &mut Vec<(String, egui::Pos2)>) {
            match s {
                egui::Shape::Text(t) => out.push((t.galley.text().to_string(), t.pos + t.galley.size() / 2.0)),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let (issues, badges) = (case.issues(), Default::default());
        let (selected, mut renaming) = (NodeId::Solver, None);
        let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(400.0, 3000.0))), time: Some(t), events, ..Default::default() };
        let mut out = ctx.run_ui(input, |ui| {
            let mut st = TreeState { selected: &selected, renaming: &mut renaming, focus_rename: false, has_part: true, busy: false, reveal: false, issues: &issues, meshes: &badges, pass: None };
            tree(ui, case, &mut st);
        });
        let mut text = vec![];
        std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
        out.drop_without_applying_deltas();
        text
    }

    /// A report carried over a plot's row: what the drop does; over a boundary, why it cannot
    /// go there; let go on the plot, the command that shows it in the plot.
    #[test]
    fn a_report_carried_over_the_tree() {
        let mut s = Session::default();
        fluidcraft_api::execute(&mut s, "monitor.add", json!({"monitor": {"name": "My plot", "reports": ["Drag force"], "x_axis": "step", "residuals": false}})).unwrap();
        let (ctx, st) = (egui::Context::default(), State::default());
        let text = frame(&ctx, &s.case, 0.0, vec![]);
        let at = |t: &str| text.iter().find(|(x, _)| x == t).map(|(_, p)| *p).unwrap_or_else(|| panic!("{t} not drawn: {text:?}"));
        let (from, plot, inlet) = (at("Drag coefficient"), at("My plot"), at("Inlet  (inlet)"));
        let button = |pos, pressed| egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed, modifiers: Default::default() };
        let mut t = 0.0;
        let mut step = |events: Vec<egui::Event>| {
            t += 0.05;
            frame(&ctx, &s.case, t, events);
            finish(&ctx, &s.case, st)
        };
        step(vec![egui::Event::PointerMoved(from), button(from, true)]);
        step(vec![egui::Event::PointerMoved(from + egui::vec2(0.0, 12.0))]);
        match step(vec![egui::Event::PointerMoved(inlet)]) {
            Some(Carried::Over(Err(why))) => assert!(why.contains("onto a plot"), "{why}"),
            other => panic!("over the inlet: {other:?}"),
        }
        match step(vec![egui::Event::PointerMoved(plot)]) {
            Some(Carried::Over(Ok(d))) => assert_eq!(d.words, "Show \"Drag coefficient\" in the plot \"My plot\""),
            other => panic!("over the plot: {other:?}"),
        }
        match step(vec![button(plot, false)]) {
            Some(Carried::Dropped(Ok(d))) => {
                assert_eq!(d.command, "monitor.set_reports");
                assert_eq!(d.params["reports"], json!(["Drag force", "Drag coefficient"]));
            }
            other => panic!("let go on the plot: {other:?}"),
        }
        assert_eq!(step(vec![egui::Event::PointerMoved(inlet)]), None, "nothing is carried any more");
    }

    #[test]
    fn what_can_be_picked_up() {
        use crate::setuptree::SetupNode as S;
        assert!(draggable(&NodeId::obj(fluidcraft::case::Kind::Report, "Drag force")) && draggable(&NodeId::Part) && draggable(&NodeId::Setup(S::Part("Hull".into()))));
        assert!(!draggable(&NodeId::Solver) && !draggable(&NodeId::Setup(S::Boundary("Tunnel".into(), "Inlet".into()))));
    }
}
