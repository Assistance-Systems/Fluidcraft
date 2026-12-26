// SPDX-License-Identifier: AGPL-3.0-or-later
//! Small monochrome icons in the simulation tree: one per kind of node, the boundary types told
//! apart (inlet, outlet, wall, symmetry, ...), and two marks: "changed by you" (a dot) and "not
//! up to date" (a ring, e.g. a mesh older than its settings). They are drawn with the painter's
//! shapes: the font has no glyphs for them.

use crate::setuptree::SetupNode;
use crate::tree::NodeId;
use eframe::egui::{self, Color32, Pos2, Rect, Shape, Stroke, Vec2};
use fluidcraft::case::{Case, Kind};
use std::collections::HashSet;
use std::sync::Arc;

/// What an icon shows.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Glyph {
    Part,
    Material,
    Physics,
    Model,
    Region,
    Inlet,
    Outlet,
    Wall,
    SlipWall,
    Symmetry,
    FreeStream,
    Sea,
    Boundary,
    Mesh,
    Solver,
    Stop,
    Report,
    Plot,
    Scene,
    Function,
    Parameter,
    Derived,
    Body,
    Panels,
    Frame,
    Zone,
    Link,
    Solid,
    Injector,
    Sound,
    Table,
    Control,
}

/// The icon of a tree node. `word` is the glossary word the tree shows for it ("Inlet",
/// "Slip wall", ...), which tells the boundary types apart.
pub fn glyph_of(node: &NodeId, word: Option<&str>) -> Option<Glyph> {
    Some(match node {
        NodeId::Part | NodeId::TunnelPart(_) => Glyph::Part,
        NodeId::Solver | NodeId::SolverPart(_) => Glyph::Solver,
        NodeId::MeshControl(..) | NodeId::MeshZone(..) => Glyph::Control,
        NodeId::RenderTest | NodeId::Group(..) => return None,
        NodeId::Displayer(..) => Glyph::Scene,
        NodeId::PartSurface(..) => Glyph::Part,
        NodeId::ReportValues | NodeId::Runs | NodeId::Study | NodeId::Table(_) => Glyph::Table,
        NodeId::Obj(k, _) => match k {
            Kind::Mesh => Glyph::Mesh,
            Kind::Stop => Glyph::Stop,
            Kind::Report => Glyph::Report,
            Kind::Monitor => Glyph::Plot,
            Kind::Scene => Glyph::Scene,
            Kind::FieldFunction => Glyph::Function,
            Kind::DerivedPart => Glyph::Derived,
            Kind::Parameter => Glyph::Parameter,
            Kind::Table => Glyph::Table,
        },
        NodeId::Setup(s) => match s {
            SetupNode::Part(_) => Glyph::Part,
            SetupNode::Material(_) => Glyph::Material,
            SetupNode::Physics(_) => Glyph::Physics,
            SetupNode::Model(..) => Glyph::Model,
            SetupNode::Region(_) => Glyph::Region,
            SetupNode::Boundary(..) => boundary_glyph(word.unwrap_or("")),
            SetupNode::Damping(..) | SetupNode::SeaMesh(_) => Glyph::Sea,
            SetupNode::Body(_) | SetupNode::Launch(_) | SetupNode::Mooring(_) => Glyph::Body,
            SetupNode::Panels(_) => Glyph::Panels,
            SetupNode::Frame(_) => Glyph::Frame,
            SetupNode::Zone(..) => Glyph::Zone,
            SetupNode::Periodic(..) | SetupNode::Interface(..) | SetupNode::Fsi(_) => Glyph::Link,
            SetupNode::Solid(_) => Glyph::Solid,
            SetupNode::Injector(_) => Glyph::Injector,
            SetupNode::Acoustics | SetupNode::AcousticSource(_) | SetupNode::Receiver(_) => Glyph::Sound,
        },
    })
}

/// The icon of a boundary by the word of its type.
pub fn boundary_glyph(word: &str) -> Glyph {
    match word.to_lowercase().as_str() {
        "inlet" | "wave inlet" => Glyph::Inlet,
        "outlet" => Glyph::Outlet,
        "wall" => Glyph::Wall,
        "slip wall" => Glyph::SlipWall,
        "symmetry" => Glyph::Symmetry,
        "free stream" => Glyph::FreeStream,
        "calm sea" => Glyph::Sea,
        _ => Glyph::Boundary,
    }
}

/// Which nodes carry a mark, by tree path.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Marks {
    /// Nodes with something you changed (a value you set, an object a template made that you edited).
    pub changed: HashSet<String>,
    /// Nodes that are not up to date (a mesh older than its settings).
    pub stale: HashSet<String>,
}

impl Marks {
    /// The nodes of `case` with a value you set or an object of a template you changed.
    pub fn of_case(case: &Case) -> Marks {
        let mut m = Marks::default();
        let r = fluidcraft_api::values::list(&case.setup, true);
        let mut nodes: Vec<String> = r["values"].as_array().into_iter().flatten().filter_map(|v| v["node"].as_str().map(String::from)).collect();
        nodes.extend(r["changed_from_template"].as_array().into_iter().flatten().filter_map(|v| v["node"].as_str().map(String::from)));
        nodes.extend(fluidcraft_api::values::solver_rows(case, true).iter().chain(fluidcraft_api::values::mesh_rows(case, true).iter()).filter_map(|v| v["node"].as_str().map(String::from)));
        for n in nodes {
            // the node and what it is in: a changed boundary marks its region
            let mut at = 0;
            let parts: Vec<&str> = n.split('/').collect();
            for (i, _) in parts.iter().enumerate() {
                at += 1;
                if at >= 2 {
                    m.changed.insert(parts[..=i].join("/"));
                }
            }
        }
        m
    }
}

fn marks_id() -> egui::Id {
    egui::Id::unique("fluidcraft_tree_marks")
}

/// Hand the marks of this frame to the tree (which draws them in `leaf_with`).
pub fn set_marks(ctx: &egui::Context, m: Arc<Marks>) {
    ctx.data_mut(|d| d.insert_temp(marks_id(), m));
}

fn marks(ctx: &egui::Context) -> Option<Arc<Marks>> {
    ctx.data(|d| d.get_temp::<Arc<Marks>>(marks_id()))
}


/// Keeps the marks until the case changes (a step in its history) or a second has passed, so
/// the walk over the setup is not made every frame.
#[derive(Default)]
pub struct MarkCache {
    key: Option<(usize, std::time::Instant)>,
    marks: Arc<Marks>,
}

impl MarkCache {
    /// The marks of `case` (`steps` is the length of its history), with the nodes in `stale`.
    pub fn get(&mut self, case: &Case, steps: usize, stale: impl IntoIterator<Item = String>) -> Arc<Marks> {
        let fresh = self.key.is_some_and(|(n, at)| n == steps && at.elapsed().as_secs_f32() < 1.0);
        if !fresh {
            self.marks = Arc::new(Marks::of_case(case));
            self.key = Some((steps, std::time::Instant::now()));
        }
        let stale: HashSet<String> = stale.into_iter().collect();
        if stale != self.marks.stale {
            self.marks = Arc::new(Marks { changed: self.marks.changed.clone(), stale });
        }
        self.marks.clone()
    }
}

// ------------------------------------------------------------------------------ drawing

/// The size of an icon, points.
pub const SIZE: f32 = 12.0;

/// A point in the icon's unit square.
fn at(r: Rect, x: f32, y: f32) -> Pos2 {
    r.min + Vec2::new(x * r.width(), y * r.height())
}

/// Paint `g` in `r` in colour `c`.
pub fn paint(p: &egui::Painter, r: Rect, g: Glyph, c: Color32) {
    let st = Stroke::new(1.1, c);
    let line = |a: (f32, f32), b: (f32, f32)| p.line_segment([at(r, a.0, a.1), at(r, b.0, b.1)], st);
    let poly = |pts: &[(f32, f32)], close: bool| {
        let v: Vec<Pos2> = pts.iter().map(|q| at(r, q.0, q.1)).collect();
        p.add(if close { Shape::closed_line(v, st) } else { Shape::line(v, st) });
    };
    let rect = |a: (f32, f32), b: (f32, f32)| {
        p.rect_stroke(Rect::from_two_pos(at(r, a.0, a.1), at(r, b.0, b.1)), 0.0, st, egui::StrokeKind::Inside);
    };
    let arrow = |from: (f32, f32), to: (f32, f32)| {
        line(from, to);
        let d = ((to.0 - from.0).signum(), (to.1 - from.1).signum());
        if (to.1 - from.1).abs() < 1e-6 {
            poly(&[(to.0 - d.0 * 0.25, to.1 - 0.22), to, (to.0 - d.0 * 0.25, to.1 + 0.22)], false);
        } else {
            poly(&[(to.0 - 0.22, to.1 - d.1 * 0.25), to, (to.0 + 0.22, to.1 - d.1 * 0.25)], false);
        }
    };
    let circle = |c0: (f32, f32), rad: f32| {
        p.circle_stroke(at(r, c0.0, c0.1), rad * r.width(), st);
    };
    match g {
        Glyph::Part => {
            poly(&[(0.5, 0.05), (0.92, 0.27), (0.92, 0.73), (0.5, 0.95), (0.08, 0.73), (0.08, 0.27)], true);
            poly(&[(0.08, 0.27), (0.5, 0.5), (0.92, 0.27)], false);
            line((0.5, 0.5), (0.5, 0.95));
        }
        Glyph::Material => poly(&[(0.5, 0.05), (0.8, 0.55), (0.5, 0.95), (0.2, 0.55)], true),
        Glyph::Physics => poly(&[(0.05, 0.55), (0.2, 0.25), (0.35, 0.55), (0.5, 0.85), (0.65, 0.55), (0.8, 0.25), (0.95, 0.55)], false),
        Glyph::Model => {
            circle((0.5, 0.5), 0.38);
            p.circle_filled(at(r, 0.5, 0.5), 0.1 * r.width(), c);
        }
        Glyph::Region => {
            rect((0.08, 0.15), (0.92, 0.85));
            line((0.08, 0.5), (0.3, 0.5));
        }
        Glyph::Inlet => {
            line((0.9, 0.1), (0.9, 0.9));
            arrow((0.05, 0.5), (0.8, 0.5));
        }
        Glyph::Outlet => {
            line((0.1, 0.1), (0.1, 0.9));
            arrow((0.2, 0.5), (0.95, 0.5));
        }
        Glyph::Wall => {
            line((0.5, 0.05), (0.5, 0.95));
            for k in 0..4 {
                let y = 0.15 + 0.22 * k as f32;
                line((0.5, y + 0.2), (0.9, y));
            }
        }
        Glyph::SlipWall => {
            line((0.15, 0.2), (0.15, 0.8));
            line((0.15, 0.5), (0.35, 0.5));
            arrow((0.45, 0.3), (0.95, 0.3));
            arrow((0.45, 0.7), (0.95, 0.7));
        }
        Glyph::Symmetry => {
            for k in 0..3 {
                let y = 0.05 + 0.34 * k as f32;
                line((0.5, y), (0.5, y + 0.2));
            }
            poly(&[(0.3, 0.3), (0.05, 0.5), (0.3, 0.7)], false);
            poly(&[(0.7, 0.3), (0.95, 0.5), (0.7, 0.7)], false);
        }
        Glyph::FreeStream => {
            arrow((0.05, 0.2), (0.95, 0.2));
            arrow((0.05, 0.5), (0.95, 0.5));
            arrow((0.05, 0.8), (0.95, 0.8));
        }
        Glyph::Sea => {
            poly(&[(0.05, 0.4), (0.25, 0.2), (0.5, 0.4), (0.75, 0.2), (0.95, 0.4)], false);
            poly(&[(0.05, 0.75), (0.25, 0.55), (0.5, 0.75), (0.75, 0.55), (0.95, 0.75)], false);
        }
        Glyph::Boundary => {
            line((0.1, 0.9), (0.9, 0.1));
            p.circle_filled(at(r, 0.1, 0.9), 0.1 * r.width(), c);
            p.circle_filled(at(r, 0.9, 0.1), 0.1 * r.width(), c);
        }
        Glyph::Mesh => {
            rect((0.08, 0.08), (0.92, 0.92));
            line((0.36, 0.08), (0.36, 0.92));
            line((0.64, 0.08), (0.64, 0.92));
            line((0.08, 0.36), (0.92, 0.36));
            line((0.08, 0.64), (0.92, 0.64));
        }
        Glyph::Solver => {
            circle((0.5, 0.5), 0.26);
            for (a, b) in [((0.5, 0.05), (0.5, 0.2)), ((0.5, 0.8), (0.5, 0.95)), ((0.05, 0.5), (0.2, 0.5)), ((0.8, 0.5), (0.95, 0.5))] {
                line(a, b);
            }
        }
        Glyph::Stop => {
            poly(&[(0.3, 0.08), (0.7, 0.08), (0.92, 0.3), (0.92, 0.7), (0.7, 0.92), (0.3, 0.92), (0.08, 0.7), (0.08, 0.3)], true);
            line((0.3, 0.5), (0.7, 0.5));
        }
        Glyph::Report => {
            line((0.08, 0.92), (0.92, 0.92));
            for (x, h) in [(0.2, 0.4), (0.45, 0.7), (0.7, 0.55)] {
                p.rect_filled(Rect::from_two_pos(at(r, x, 0.88 - h), at(r, x + 0.16, 0.88)), 0.0, c);
            }
        }
        Glyph::Plot => {
            poly(&[(0.08, 0.08), (0.08, 0.92), (0.95, 0.92)], false);
            poly(&[(0.2, 0.7), (0.4, 0.4), (0.6, 0.6), (0.9, 0.2)], false);
        }
        Glyph::Scene => {
            rect((0.05, 0.2), (0.95, 0.8));
            circle((0.5, 0.5), 0.14);
        }
        Glyph::Function => {
            poly(&[(0.7, 0.1), (0.5, 0.1), (0.4, 0.4), (0.3, 0.9)], false);
            line((0.25, 0.4), (0.65, 0.4));
            line((0.55, 0.55), (0.95, 0.9));
            line((0.55, 0.9), (0.95, 0.55));
        }
        Glyph::Parameter => {
            line((0.05, 0.5), (0.95, 0.5));
            p.circle_filled(at(r, 0.35, 0.5), 0.17 * r.width(), c);
        }
        Glyph::Derived => poly(&[(0.3, 0.25), (0.95, 0.25), (0.7, 0.8), (0.05, 0.8)], true),
        Glyph::Body => {
            circle((0.5, 0.5), 0.3);
            line((0.5, 0.05), (0.5, 0.95));
            line((0.05, 0.5), (0.95, 0.5));
        }
        Glyph::Panels => {
            poly(&[(0.08, 0.9), (0.5, 0.1), (0.92, 0.9)], true);
            line((0.29, 0.5), (0.71, 0.5));
            line((0.5, 0.5), (0.5, 0.9));
        }
        Glyph::Frame => {
            arrow((0.15, 0.85), (0.15, 0.1));
            arrow((0.15, 0.85), (0.9, 0.85));
        }
        Glyph::Zone => {
            for k in 0..3 {
                let y = 0.1 + 0.38 * k as f32;
                p.add(Shape::dashed_line(&[at(r, 0.08, y), at(r, 0.92, y)], st, 2.0, 1.5));
            }
        }
        Glyph::Link => {
            circle((0.28, 0.5), 0.2);
            circle((0.72, 0.5), 0.2);
        }
        Glyph::Solid => {
            p.rect_filled(Rect::from_two_pos(at(r, 0.12, 0.12), at(r, 0.88, 0.88)), 1.0, c);
        }
        Glyph::Injector => {
            line((0.1, 0.5), (0.4, 0.5));
            for (x, y) in [(0.6, 0.25), (0.75, 0.5), (0.6, 0.75), (0.9, 0.35), (0.9, 0.65)] {
                p.circle_filled(at(r, x, y), 0.07 * r.width(), c);
            }
        }
        Glyph::Sound => {
            poly(&[(0.1, 0.4), (0.3, 0.4), (0.5, 0.2), (0.5, 0.8), (0.3, 0.6), (0.1, 0.6)], true);
            poly(&[(0.65, 0.35), (0.78, 0.5), (0.65, 0.65)], false);
            poly(&[(0.78, 0.2), (0.95, 0.5), (0.78, 0.8)], false);
        }
        Glyph::Table => {
            rect((0.08, 0.15), (0.92, 0.85));
            line((0.08, 0.4), (0.92, 0.4));
            line((0.4, 0.15), (0.4, 0.85));
        }
        Glyph::Control => {
            circle((0.5, 0.5), 0.38);
            circle((0.5, 0.5), 0.16);
        }
    }
}

/// Draw the icon of `node` (with its marks), ahead of its name in the tree. Nodes without an
/// icon take no room.
pub fn node_icon(ui: &mut egui::Ui, node: &NodeId, word: Option<&str>) {
    let Some(g) = glyph_of(node, word) else { return };
    let (r, resp) = ui.allocate_exact_size(Vec2::splat(SIZE), egui::Sense::hover());
    if !ui.is_rect_visible(r) {
        return;
    }
    let c = ui.visuals().weak_text_color();
    paint(ui.painter(), r.shrink(0.5), g, c);
    let Some(m) = marks(ui.ctx()) else { return };
    let path = node.path();
    let mut tip = vec![];
    if m.changed.contains(&path) {
        // a filled dot in the corner: you changed something here
        ui.painter().circle_filled(r.right_bottom() - Vec2::splat(1.5), 2.6, ui.visuals().hyperlink_color);
        tip.push("changed by you (a value you set, or an object you edited)");
    }
    if m.stale.contains(&path) {
        // a ring in the other corner: out of date
        ui.painter().circle_stroke(r.right_top() + Vec2::new(-1.5, 1.5), 2.6, Stroke::new(1.4, crate::preflight::WARN));
        tip.push("not up to date: generate it again");
    }
    if !tip.is_empty() {
        resp.on_hover_text(tip.join("; "));
    }
}

/// A pin, for a pinned case in the recent list.
pub fn pin(ui: &mut egui::Ui) {
    let (r, resp) = ui.allocate_exact_size(Vec2::splat(SIZE), egui::Sense::hover());
    let c = ui.visuals().weak_text_color();
    let p = ui.painter();
    p.circle_filled(at(r, 0.55, 0.35), 0.28 * r.width(), c);
    p.line_segment([at(r, 0.45, 0.55), at(r, 0.1, 0.95)], Stroke::new(1.3, c));
    resp.on_hover_text("Pinned: stays on top of the list");
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setuptree::Model;

    fn b(r: &str, n: &str) -> NodeId {
        NodeId::Setup(SetupNode::Boundary(r.into(), n.into()))
    }

    #[test]
    fn boundary_types_have_icons_of_their_own() {
        let words = ["Inlet", "Outlet", "Wall", "Slip wall", "Symmetry", "Free stream", "Calm sea", "Boundary"];
        let icons: Vec<Glyph> = words.iter().map(|w| glyph_of(&b("R", "B"), Some(w)).unwrap()).collect();
        let distinct: HashSet<Glyph> = icons.iter().copied().collect();
        assert_eq!(distinct.len(), words.len(), "{icons:?}");
        assert_eq!(boundary_glyph("Wave inlet"), Glyph::Inlet);
        assert_eq!(boundary_glyph("something new"), Glyph::Boundary, "an unknown type still gets an icon");
    }

    #[test]
    fn every_kind_has_an_icon_and_the_render_test_none() {
        let kinds = [Kind::Mesh, Kind::Stop, Kind::Report, Kind::Monitor, Kind::Scene, Kind::FieldFunction, Kind::DerivedPart, Kind::Parameter];
        let set: HashSet<Glyph> = kinds.iter().map(|k| glyph_of(&NodeId::obj(*k, "x"), None).unwrap()).collect();
        assert_eq!(set.len(), kinds.len(), "one icon per kind");
        assert_eq!(glyph_of(&NodeId::RenderTest, None), None);
        assert_eq!(glyph_of(&NodeId::Solver, None), Some(Glyph::Solver));
        assert_eq!(glyph_of(&NodeId::Setup(SetupNode::Model("P".into(), Model::Time)), None), Some(Glyph::Model));
    }

    #[test]
    fn every_glyph_paints() {
        let ctx = egui::Context::default();
        let all = [
            Glyph::Part, Glyph::Material, Glyph::Physics, Glyph::Model, Glyph::Region, Glyph::Inlet, Glyph::Outlet, Glyph::Wall, Glyph::SlipWall, Glyph::Symmetry, Glyph::FreeStream, Glyph::Sea,
            Glyph::Boundary, Glyph::Mesh, Glyph::Solver, Glyph::Stop, Glyph::Report, Glyph::Plot, Glyph::Scene, Glyph::Function, Glyph::Parameter, Glyph::Derived, Glyph::Body,
            Glyph::Panels, Glyph::Frame, Glyph::Zone, Glyph::Link, Glyph::Solid, Glyph::Injector, Glyph::Sound, Glyph::Table, Glyph::Control,
        ];
        let out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let r = Rect::from_min_size(Pos2::new(10.0, 10.0), Vec2::splat(SIZE));
            for g in all {
                paint(ui.painter(), r, g, Color32::GRAY);
            }
        });
        assert!(!out.shapes.is_empty(), "icons are shapes");
        out.drop_without_applying_deltas();
    }

    #[test]
    fn marks_follow_what_you_changed_and_what_is_out_of_date() {
        let c = Case::default();
        assert!(Marks::of_case(&c).changed.is_empty(), "a new case has nothing you changed");
        let mut cache = MarkCache::default();
        let a = cache.get(&c, 0, vec!["meshes/Mesh".to_string()]);
        assert!(a.stale.contains("meshes/Mesh"));
        let b2 = cache.get(&c, 0, vec![]);
        assert!(b2.stale.is_empty(), "a mesh that is up to date again loses its mark");
    }
}
