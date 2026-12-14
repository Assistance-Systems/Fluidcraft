// SPDX-License-Identifier: AGPL-3.0-or-later
//! The ribbon's icons, drawn with the painter's shapes on a grid of 24 by 24.

use eframe::egui::{self, Color32, Pos2, Rect, Shape, Stroke};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Icon {
    Import,
    Cube,
    Plane,
    Sphere,
    Line,
    Point,
    Isosurface,
    Mesh,
    ImportMesh,
    Check,
    Cross,
    Models,
    Material,
    Boundary,
    Initial,
    Function,
    Units,
    Play,
    Stop,
    Step,
    Restart,
    Continue,
    Clock,
    Shield,
    Section,
    Surface,
    Streamlines,
    Vectors,
    Vortex,
    Plot,
    Table,
    Report,
    Export,
    Film,
    Camera,
    Folder,
    Sliders,
    Versions,
    Compare,
    Split,
    Single,
    Theme,
    Help,
    Keys,
    Save,
    Undo,
    Redo,
    Back,
    Forward,
}

#[cfg(test)]
impl Icon {
    const ALL: [Icon; 49] = [
        Icon::Import, Icon::Cube, Icon::Plane, Icon::Sphere, Icon::Line, Icon::Point, Icon::Isosurface, Icon::Mesh, Icon::ImportMesh, Icon::Check,
        Icon::Cross, Icon::Models, Icon::Material, Icon::Boundary, Icon::Initial, Icon::Function, Icon::Units, Icon::Play, Icon::Stop, Icon::Step,
        Icon::Restart, Icon::Continue, Icon::Clock, Icon::Shield, Icon::Section, Icon::Surface, Icon::Streamlines, Icon::Vectors, Icon::Vortex, Icon::Plot,
        Icon::Table, Icon::Report, Icon::Export, Icon::Film, Icon::Camera, Icon::Folder, Icon::Sliders, Icon::Versions, Icon::Compare, Icon::Split,
        Icon::Single, Icon::Theme, Icon::Help, Icon::Keys, Icon::Save, Icon::Undo, Icon::Redo, Icon::Back, Icon::Forward,
    ];
}

/// One stroke of an icon.
enum Mark {
    /// A line through the points.
    Line(&'static [(f32, f32)]),
    /// A circle: centre and radius.
    Ring(f32, f32, f32),
    /// A filled convex shape.
    Fill(&'static [(f32, f32)]),
    /// A filled dot: centre and radius.
    Dot(f32, f32, f32),
}

use Mark::{Dot, Fill, Line, Ring};

fn marks(icon: Icon) -> &'static [Mark] {
    match icon {
        Icon::Import => &[Line(&[(12.0, 3.0), (12.0, 14.0)]), Line(&[(7.0, 10.0), (12.0, 15.0), (17.0, 10.0)]), Line(&[(4.0, 16.0), (4.0, 21.0), (20.0, 21.0), (20.0, 16.0)])],
        Icon::Cube => &[Line(&[(12.0, 3.0), (20.0, 7.5), (20.0, 16.5), (12.0, 21.0), (4.0, 16.5), (4.0, 7.5), (12.0, 3.0)]), Line(&[(4.0, 7.5), (12.0, 12.0), (20.0, 7.5)]), Line(&[(12.0, 12.0), (12.0, 21.0)])],
        Icon::Plane => &[Line(&[(3.0, 16.0), (9.0, 6.0), (21.0, 8.0), (15.0, 18.0), (3.0, 16.0)])],
        Icon::Sphere => &[Ring(12.0, 12.0, 9.0), Line(&[(3.0, 12.0), (7.0, 15.0), (12.0, 16.0), (17.0, 15.0), (21.0, 12.0)])],
        Icon::Line => &[Line(&[(5.0, 19.0), (19.0, 5.0)]), Dot(5.0, 19.0, 2.5), Dot(19.0, 5.0, 2.5)],
        Icon::Point => &[Ring(12.0, 12.0, 6.0), Dot(12.0, 12.0, 2.0), Line(&[(12.0, 2.0), (12.0, 6.0)]), Line(&[(12.0, 18.0), (12.0, 22.0)]), Line(&[(2.0, 12.0), (6.0, 12.0)]), Line(&[(18.0, 12.0), (22.0, 12.0)])],
        Icon::Isosurface => &[Line(&[(3.0, 15.0), (7.0, 8.0), (12.0, 11.0), (17.0, 5.0), (21.0, 10.0)]), Line(&[(3.0, 20.0), (8.0, 14.0), (13.0, 17.0), (18.0, 12.0), (21.0, 16.0)])],
        Icon::Mesh => &[Line(&[(3.0, 4.0), (21.0, 4.0), (21.0, 20.0), (3.0, 20.0), (3.0, 4.0)]), Line(&[(3.0, 12.0), (21.0, 12.0)]), Line(&[(9.0, 4.0), (9.0, 20.0)]), Line(&[(15.0, 4.0), (15.0, 20.0)]), Line(&[(3.0, 4.0), (21.0, 20.0)])],
        Icon::ImportMesh => &[Line(&[(3.0, 11.0), (21.0, 11.0), (21.0, 21.0), (3.0, 21.0), (3.0, 11.0)]), Line(&[(12.0, 11.0), (12.0, 21.0)]), Line(&[(12.0, 2.0), (12.0, 8.0)]), Line(&[(9.0, 5.5), (12.0, 8.5), (15.0, 5.5)])],
        Icon::Check => &[Line(&[(4.0, 12.0), (9.5, 18.0), (20.0, 6.0)])],
        Icon::Cross => &[Line(&[(6.0, 6.0), (18.0, 18.0)]), Line(&[(18.0, 6.0), (6.0, 18.0)])],
        Icon::Models => &[Line(&[(12.0, 3.0), (21.0, 8.0), (12.0, 13.0), (3.0, 8.0), (12.0, 3.0)]), Line(&[(3.0, 12.5), (12.0, 17.5), (21.0, 12.5)]), Line(&[(3.0, 16.5), (12.0, 21.5), (21.0, 16.5)])],
        Icon::Material => &[Line(&[(12.0, 3.0), (16.0, 8.5), (18.0, 14.0), (16.0, 19.0), (12.0, 21.0), (8.0, 19.0), (6.0, 14.0), (8.0, 8.5), (12.0, 3.0)])],
        Icon::Boundary => &[Line(&[(4.0, 3.0), (4.0, 21.0)]), Line(&[(20.0, 3.0), (20.0, 21.0)]), Line(&[(7.0, 12.0), (16.0, 12.0)]), Line(&[(13.0, 9.0), (16.5, 12.0), (13.0, 15.0)])],
        Icon::Initial => &[Line(&[(6.0, 21.0), (6.0, 3.0), (19.0, 6.0), (13.0, 9.0), (19.0, 13.0), (6.0, 13.0)])],
        Icon::Function => &[Line(&[(15.0, 3.0), (12.0, 4.0), (11.0, 8.0), (9.0, 20.0), (6.0, 21.0)]), Line(&[(7.0, 10.0), (15.0, 10.0)]), Line(&[(14.0, 14.0), (20.0, 20.0)]), Line(&[(20.0, 14.0), (14.0, 20.0)])],
        Icon::Units => &[Line(&[(3.0, 15.0), (15.0, 3.0), (21.0, 9.0), (9.0, 21.0), (3.0, 15.0)]), Line(&[(7.0, 11.0), (10.0, 14.0)]), Line(&[(11.0, 7.0), (14.0, 10.0)])],
        Icon::Play => &[Fill(&[(7.0, 4.0), (20.0, 12.0), (7.0, 20.0)])],
        Icon::Stop => &[Fill(&[(6.0, 6.0), (18.0, 6.0), (18.0, 18.0), (6.0, 18.0)])],
        Icon::Step => &[Fill(&[(5.0, 5.0), (15.0, 12.0), (5.0, 19.0)]), Line(&[(18.0, 5.0), (18.0, 19.0)])],
        Icon::Restart => &[Line(&[(6.0, 8.0), (9.0, 5.0), (13.0, 4.0), (17.0, 6.0), (20.0, 10.0), (20.0, 14.0), (17.0, 18.0), (13.0, 20.0), (9.0, 19.0), (6.0, 16.0)]), Line(&[(5.0, 3.0), (6.0, 8.0), (11.0, 8.0)])],
        Icon::Continue => &[Line(&[(5.0, 5.0), (5.0, 19.0)]), Fill(&[(9.0, 5.0), (20.0, 12.0), (9.0, 19.0)])],
        Icon::Clock => &[Ring(12.0, 12.0, 9.0), Line(&[(12.0, 7.0), (12.0, 12.0), (16.0, 14.0)])],
        Icon::Shield => &[Line(&[(12.0, 3.0), (20.0, 6.0), (19.0, 14.0), (12.0, 21.0), (5.0, 14.0), (4.0, 6.0), (12.0, 3.0)]), Line(&[(8.5, 12.0), (11.0, 14.5), (15.5, 9.0)])],
        Icon::Section => &[Line(&[(8.0, 3.0), (16.0, 6.0), (16.0, 21.0), (8.0, 18.0), (8.0, 3.0)]), Line(&[(2.0, 12.0), (8.0, 12.0)]), Line(&[(16.0, 12.0), (22.0, 12.0)])],
        Icon::Surface => &[Ring(12.0, 12.0, 9.0), Dot(9.0, 9.0, 2.5)],
        Icon::Streamlines => &[Line(&[(3.0, 7.0), (9.0, 7.0), (13.0, 4.0), (18.0, 4.0), (21.0, 6.0)]), Line(&[(3.0, 12.0), (10.0, 12.0), (14.0, 10.0), (21.0, 11.0)]), Line(&[(3.0, 17.0), (9.0, 17.0), (13.0, 20.0), (18.0, 19.0), (21.0, 17.0)])],
        Icon::Vectors => &[Line(&[(3.0, 8.0), (14.0, 8.0)]), Line(&[(11.0, 5.0), (15.0, 8.0), (11.0, 11.0)]), Line(&[(8.0, 17.0), (20.0, 17.0)]), Line(&[(17.0, 14.0), (21.0, 17.0), (17.0, 20.0)])],
        Icon::Vortex => &[Line(&[(12.0, 12.0), (14.0, 11.0), (14.5, 14.0), (11.0, 15.5), (8.0, 13.0), (8.5, 8.5), (13.0, 6.5), (18.0, 9.0), (18.5, 15.0), (14.0, 20.0), (7.0, 19.0), (4.0, 13.0), (5.0, 6.0)])],
        Icon::Plot => &[Line(&[(4.0, 4.0), (4.0, 20.0), (20.0, 20.0)]), Line(&[(6.0, 15.0), (10.0, 9.0), (13.0, 13.0), (19.0, 6.0)])],
        Icon::Table => &[Line(&[(3.0, 4.0), (21.0, 4.0), (21.0, 20.0), (3.0, 20.0), (3.0, 4.0)]), Line(&[(3.0, 9.0), (21.0, 9.0)]), Line(&[(3.0, 14.5), (21.0, 14.5)]), Line(&[(10.0, 9.0), (10.0, 20.0)])],
        Icon::Report => &[Line(&[(6.0, 3.0), (14.0, 3.0), (19.0, 8.0), (19.0, 21.0), (6.0, 21.0), (6.0, 3.0)]), Line(&[(9.0, 11.0), (16.0, 11.0)]), Line(&[(9.0, 15.0), (16.0, 15.0)])],
        Icon::Export => &[Line(&[(12.0, 15.0), (12.0, 4.0)]), Line(&[(7.0, 8.0), (12.0, 3.0), (17.0, 8.0)]), Line(&[(4.0, 16.0), (4.0, 21.0), (20.0, 21.0), (20.0, 16.0)])],
        Icon::Film => &[Line(&[(3.0, 5.0), (21.0, 5.0), (21.0, 19.0), (3.0, 19.0), (3.0, 5.0)]), Fill(&[(10.0, 9.0), (15.5, 12.0), (10.0, 15.0)])],
        Icon::Camera => &[Line(&[(3.0, 8.0), (7.0, 8.0), (9.0, 5.0), (15.0, 5.0), (17.0, 8.0), (21.0, 8.0), (21.0, 19.0), (3.0, 19.0), (3.0, 8.0)]), Ring(12.0, 13.0, 3.5)],
        Icon::Folder => &[Line(&[(3.0, 5.0), (9.0, 5.0), (11.0, 8.0), (21.0, 8.0), (21.0, 19.0), (3.0, 19.0), (3.0, 5.0)])],
        Icon::Sliders => &[Line(&[(3.0, 7.0), (21.0, 7.0)]), Line(&[(3.0, 17.0), (21.0, 17.0)]), Dot(9.0, 7.0, 3.0), Dot(15.0, 17.0, 3.0)],
        Icon::Versions => &[Ring(12.0, 12.0, 9.0), Line(&[(12.0, 12.0), (12.0, 7.0)]), Line(&[(12.0, 12.0), (7.0, 12.0)])],
        Icon::Compare => &[Line(&[(4.0, 4.0), (10.0, 4.0), (10.0, 20.0), (4.0, 20.0), (4.0, 4.0)]), Line(&[(14.0, 4.0), (20.0, 4.0), (20.0, 20.0), (14.0, 20.0), (14.0, 4.0)])],
        Icon::Split => &[Line(&[(3.0, 4.0), (21.0, 4.0), (21.0, 20.0), (3.0, 20.0), (3.0, 4.0)]), Line(&[(12.0, 4.0), (12.0, 20.0)])],
        Icon::Single => &[Line(&[(3.0, 4.0), (21.0, 4.0), (21.0, 20.0), (3.0, 20.0), (3.0, 4.0)])],
        Icon::Theme => &[Ring(12.0, 12.0, 8.0), Fill(&[(12.0, 4.0), (16.0, 5.1), (18.9, 8.0), (20.0, 12.0), (18.9, 16.0), (16.0, 18.9), (12.0, 20.0)])],
        Icon::Help => &[Ring(12.0, 12.0, 9.0), Line(&[(9.0, 9.5), (10.0, 7.5), (12.0, 7.0), (14.0, 7.5), (15.0, 9.5), (12.0, 13.0), (12.0, 14.5)]), Dot(12.0, 17.5, 1.2)],
        Icon::Keys => &[Line(&[(2.0, 7.0), (22.0, 7.0), (22.0, 17.0), (2.0, 17.0), (2.0, 7.0)]), Dot(6.0, 10.5, 1.0), Dot(10.0, 10.5, 1.0), Dot(14.0, 10.5, 1.0), Dot(18.0, 10.5, 1.0), Line(&[(7.0, 14.0), (17.0, 14.0)])],
        Icon::Save => &[Line(&[(4.0, 4.0), (16.0, 4.0), (20.0, 8.0), (20.0, 20.0), (4.0, 20.0), (4.0, 4.0)]), Line(&[(8.0, 4.0), (8.0, 9.0), (15.0, 9.0)]), Line(&[(8.0, 20.0), (8.0, 14.0), (16.0, 14.0), (16.0, 20.0)])],
        Icon::Undo => &[Line(&[(9.0, 5.0), (4.0, 10.0), (9.0, 15.0)]), Line(&[(4.0, 10.0), (15.0, 10.0), (19.0, 12.0), (20.0, 16.0), (19.0, 19.0)])],
        Icon::Redo => &[Line(&[(15.0, 5.0), (20.0, 10.0), (15.0, 15.0)]), Line(&[(20.0, 10.0), (9.0, 10.0), (5.0, 12.0), (4.0, 16.0), (5.0, 19.0)])],
        Icon::Back => &[Line(&[(15.0, 5.0), (8.0, 12.0), (15.0, 19.0)])],
        Icon::Forward => &[Line(&[(9.0, 5.0), (16.0, 12.0), (9.0, 19.0)])],
    }
}

/// Draw `icon` in the square middle of `r`.
pub fn paint(p: &egui::Painter, r: Rect, icon: Icon, c: Color32) {
    let k = r.width().min(r.height()) / 24.0;
    let origin = r.center() - egui::vec2(12.0, 12.0) * k;
    let at = |&(x, y): &(f32, f32)| -> Pos2 { origin + egui::vec2(x, y) * k };
    let stroke = Stroke::new((1.6 * k).max(1.0), c);
    for m in marks(icon) {
        match m {
            Line(pts) => {
                p.add(Shape::line(pts.iter().map(at).collect(), stroke));
            }
            Ring(x, y, radius) => {
                p.circle_stroke(at(&(*x, *y)), radius * k, stroke);
            }
            Fill(pts) => {
                p.add(Shape::convex_polygon(pts.iter().map(at).collect(), c, Stroke::NONE));
            }
            Dot(x, y, radius) => {
                p.circle_filled(at(&(*x, *y)), radius * k, c);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_icon_stays_on_its_grid() {
        for i in Icon::ALL {
            let pts: Vec<(f32, f32)> = marks(i)
                .iter()
                .flat_map(|m| match m {
                    Line(p) | Fill(p) => p.to_vec(),
                    Ring(x, y, r) | Dot(x, y, r) => vec![(x - r, y - r), (x + r, y + r)],
                })
                .collect();
            assert!(!pts.is_empty(), "{i:?}");
            assert!(pts.iter().all(|&(x, y)| (0.0..=24.0).contains(&x) && (0.0..=24.0).contains(&y)), "{i:?}");
        }
    }
}
