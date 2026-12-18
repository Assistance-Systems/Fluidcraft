// SPDX-License-Identifier: AGPL-3.0-or-later
//! The ribbon under the menu: a tab per part of the work, each with named groups of icon
//! buttons. What a button asks for is mostly an action of the command palette, so the ribbon,
//! the palette and the menus do the same thing. The dot on a tab says how the case's problems
//! stand there.

use crate::palette::Act as Pal;
use crate::ribbon_icons::{paint, Icon};
use crate::scene_editor::Starter;
use crate::derived_parts::NewPart;
use eframe::egui::{self, vec2, Align2, Color32, FontId, RichText, Sense, Stroke, StrokeKind};
use fluidcraft::case::{CaseIssue, Severity};

/// The tabs, in the order of the work.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Tab {
    #[default]
    Geometry,
    Mesh,
    Physics,
    Solve,
    Results,
    Study,
    View,
}

impl Tab {
    pub const ALL: [Tab; 7] = [Tab::Geometry, Tab::Mesh, Tab::Physics, Tab::Solve, Tab::Results, Tab::Study, Tab::View];

    pub fn label(self) -> &'static str {
        match self {
            Tab::Geometry => "Geometry",
            Tab::Mesh => "Mesh",
            Tab::Physics => "Physics",
            Tab::Solve => "Solve",
            Tab::Results => "Results",
            Tab::Study => "Study",
            Tab::View => "Scene",
        }
    }
}

/// A node of the set-up a button goes to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Go {
    Geometry,
    Material,
    Boundaries,
    Initial,
}

/// What a button asks for.
#[derive(Clone, Debug, PartialEq)]
pub enum Act {
    Palette(Pal),
    Go(Go),
    CheckMesh,
    SelectModels,
    FieldFunctions,
    Continue,
    Animation,
}

pub struct Button {
    pub label: String,
    pub icon: Icon,
    pub tip: &'static str,
    pub act: Act,
}

pub struct Group {
    pub name: &'static str,
    pub buttons: Vec<Button>,
}

fn b(label: &str, icon: Icon, tip: &'static str, act: Act) -> Button {
    Button { label: label.into(), icon, tip, act }
}

fn p(label: &str, icon: Icon, tip: &'static str, act: Pal) -> Button {
    b(label, icon, tip, Act::Palette(act))
}

fn group(name: &'static str, buttons: Vec<Button>) -> Group {
    Group { name, buttons }
}

/// The groups of `tab`. `plots` are the case's plots, shown under Results.
pub fn groups(tab: Tab, plots: &[String]) -> Vec<Group> {
    match tab {
        Tab::Geometry => vec![
            group("Parts", vec![p("Import part", Icon::Import, "Import STL, 3MF or STEP files, a unit each", Pal::ImportPart), b("Geometry", Icon::Cube, "Show the parts in their tunnel", Act::Go(Go::Geometry))]),
            group(
                "Derived parts",
                vec![
                    p("Plane", Icon::Plane, "A plane to look at the flow on", Pal::NewDerivedPart(NewPart::Plane)),
                    p("Sphere", Icon::Sphere, "A sphere to look at the flow on", Pal::NewDerivedPart(NewPart::Sphere)),
                    p("Line", Icon::Line, "A line to plot along", Pal::NewDerivedPart(NewPart::Line)),
                    p("Point", Icon::Point, "A point to read values at", Pal::NewDerivedPart(NewPart::Point)),
                    p("Isosurface", Icon::Isosurface, "Where a field has one value", Pal::NewDerivedPart(NewPart::Isosurface)),
                ],
            ),
        ],
        Tab::Mesh => vec![group(
            "Mesh",
            vec![
                p("Generate", Icon::Mesh, "Make the mesh selected in the tree, else the solver's, keep it with the case so runs use it, and show it", Pal::GenerateMesh),
                p("Import", Icon::ImportMesh, "A Gmsh or OpenFOAM mesh as a new mesh", Pal::ImportMesh),
                b("Check", Icon::Check, "Make or read the mesh as a run would and check its quality", Act::CheckMesh),
                p("Clear", Icon::Cross, "Forget the kept mesh: the next run meshes first", Pal::ClearMesh),
            ],
        )],
        Tab::Physics => vec![
            group("Models", vec![b("Models", Icon::Models, "Choose the models of the physics", Act::SelectModels)]),
            group(
                "Set-up",
                vec![
                    b("Materials", Icon::Material, "The fluids and solids of the case", Act::Go(Go::Material)),
                    b("Boundaries", Icon::Boundary, "What happens at the sides of the region", Act::Go(Go::Boundaries)),
                    b("Initial", Icon::Initial, "What the flow starts from", Act::Go(Go::Initial)),
                ],
            ),
            group(
                "Numbers",
                vec![
                    b("Functions", Icon::Function, "Fields made from others by an expression", Act::FieldFunctions),
                    p("Units", Icon::Units, "The units numbers are shown and typed in", Pal::Units),
                ],
            ),
        ],
        // Run and Stop are the big button left of the tabs
        Tab::Solve => vec![group(
            "Solution",
            vec![
                p("Initialize", Icon::Initial, "Set the solution up from the initial conditions without running it", Pal::Initialize),
                p("Step", Icon::Step, "Run the Step count of steps", Pal::Step),
                p("Start over", Icon::Restart, "Clear the solution and run from the initial conditions", Pal::StartOver),
                b("Continue", Icon::Continue, "Continue a run from its restart file", Act::Continue),
                p("Clear", Icon::Cross, "Clear the solution of the latest run; its folder stays", Pal::ClearSolution),
                p("Jobs", Icon::Clock, "Runs that go on in the background", Pal::Jobs),
            ],
        )],
        Tab::Results => {
            let mut v = vec![group(
                "New scene",
                vec![
                    p("Section", Icon::Section, "A section coloured by velocity", Pal::NewFieldScene(Starter::Scalar)),
                    p("Pressure", Icon::Surface, "The part coloured by pressure", Pal::NewFieldScene(Starter::Pressure)),
                    p("Streamlines", Icon::Streamlines, "Streamlines from a seed line", Pal::NewFieldScene(Starter::Streamlines)),
                    p("Vectors", Icon::Vectors, "Velocity arrows on a section", Pal::NewFieldScene(Starter::Vector)),
                    p("Vortices", Icon::Vortex, "The vortex cores as a surface", Pal::NewFieldScene(Starter::Vortices)),
                ],
            )];
            let mut shown: Vec<Button> = plots
                .iter()
                .take(3)
                .map(|n| p(n.trim_end_matches(" monitor"), Icon::Plot, "Show this plot", Pal::Select(crate::tree::NodeId::obj(fluidcraft::case::Kind::Monitor, n))))
                .collect();
            shown.push(p("Values", Icon::Table, "Every report's latest value, mean, minimum and maximum", Pal::ReportValues));
            v.push(group("Plots", shown));
            v.push(group(
                "Share",
                vec![
                    p("Report", Icon::Report, "Results, settings and their sources on one page", Pal::Report),
                    p("Export", Icon::Export, "The flow field for ParaView", Pal::ExportFields),
                    b("Animation", Icon::Film, "The saved states as pictures and an MP4", Act::Animation),
                    p("Blender", Icon::Camera, "A photo-realistic picture or video of a scene", Pal::Blender),
                    p("States", Icon::Folder, "Open a moment a run saved", Pal::SavedStates),
                ],
            ));
            v
        }
        Tab::Study => vec![
            group(
                "Study",
                vec![
                    p("Parameter study", Icon::Sliders, "Vary inputs from a table", Pal::Study),
                    p("New parameter", Icon::Function, "A named value that numbers follow", Pal::NewParameter),
                ],
            ),
            group(
                "Trust",
                vec![
                    p("Best practice", Icon::Shield, "Check the case against CFD guidelines", Pal::Advisor),
                    p("Compare", Icon::Compare, "What differs between this case and another case file", Pal::Compare),
                    p("Versions", Icon::Versions, "Keep, compare and restore named versions", Pal::Versions),
                    p("History", Icon::Clock, "Go back to any step; the journal of commands", Pal::History),
                ],
            ),
        ],
        Tab::View => vec![
            group("Layout", vec![p("Split", Icon::Split, "Two views side by side, or back to one", Pal::SplitView), p("One view", Icon::Single, "One view in the work area", Pal::ResetLayout)]),
            group("Look", vec![p("Light/dark", Icon::Theme, "Switch between the light and the dark theme", Pal::DarkTheme)]),
            group("Help", vec![p("Guide", Icon::Help, "The manual, inside Studio", Pal::Guide), p("Keys", Icon::Keys, "Every key, where it works and what it does", Pal::Keys)]),
        ],
    }
}

/// The tab whose work the node at `path` belongs to.
pub fn tab_of_node(path: &str) -> Option<Tab> {
    Some(match path.split('/').next().unwrap_or("") {
        "geometry" | "parts" => Tab::Geometry,
        "meshes" => Tab::Mesh,
        "physics" | "materials" | "regions" => Tab::Physics,
        "solver" | "solvers" | "stopping" => Tab::Solve,
        "reports" | "plots" | "monitors" | "scenes" | "derived_parts" => Tab::Results,
        "parameters" => Tab::Study,
        _ => return None,
    })
}

/// The worst of the issues on `tab`'s nodes: None when there is none.
pub fn worst(issues: &[CaseIssue], tab: Tab) -> Option<Severity> {
    let mine = issues.iter().filter(|i| tab_of_node(&i.node.0) == Some(tab));
    let mut found = None;
    for i in mine {
        if i.is_error() {
            return Some(Severity::Error);
        }
        if i.severity == Severity::Warning {
            found = Some(Severity::Warning);
        }
    }
    found
}

/// The dot of a tab: red or orange for its problems, green when it has none; the last three
/// tabs are not steps of the set-up and have none.
pub fn dot(issues: &[CaseIssue], tab: Tab) -> Option<Color32> {
    if matches!(tab, Tab::Results | Tab::Study | Tab::View) {
        return None;
    }
    Some(match worst(issues, tab) {
        Some(Severity::Error) => crate::preflight::ERR,
        Some(_) => crate::preflight::WARN,
        None => crate::preflight::OK,
    })
}

/// The row of tab names, with their dots.
pub fn tabs(ui: &mut egui::Ui, tab: &mut Tab, issues: &[CaseIssue]) {
    for t in Tab::ALL {
        let dot = dot(issues, t);
        let text = if dot.is_some() { format!("{}    ", t.label()) } else { t.label().to_string() };
        let r = ui.selectable_label(*tab == t, text);
        if let Some(c) = dot {
            // a ring of the panel's colour keeps the dot readable on the picked tab's blue
            let at = r.rect.right_center() - vec2(9.0, 0.0);
            ui.painter().circle_filled(at, 4.5, ui.visuals().panel_fill);
            ui.painter().circle_filled(at, 3.0, c);
        }
        if r.clicked() {
            *tab = t;
        }
    }
}

/// An icon over its name. Greyed, with `why` as its hover, when `why` says it cannot be used.
pub fn big_button(ui: &mut egui::Ui, label: &str, icon: Icon, tip: &str, why: Option<&str>, colour: Option<Color32>) -> egui::Response {
    let font = FontId::proportional(11.5);
    let width = ui.fonts_mut(|f| f.layout_no_wrap(label.to_string(), font.clone(), Color32::PLACEHOLDER).size().x);
    let size = vec2((width + 10.0).max(52.0), 46.0);
    let enabled = why.is_none();
    let (rect, r) = ui.allocate_exact_size(size, if enabled { Sense::click() } else { Sense::hover() });
    r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, enabled, label));
    let v = ui.visuals();
    let text = if enabled { v.text_color() } else { v.weak_text_color().gamma_multiply(0.6) };
    let accent = colour.unwrap_or(if v.dark_mode { Color32::from_rgb(110, 174, 255) } else { Color32::from_rgb(36, 100, 200) });
    let icon_colour = if enabled { accent } else { text };
    let painter = ui.painter();
    if enabled && (r.hovered() || r.has_focus()) {
        painter.rect(rect, 5.0, v.widgets.hovered.weak_bg_fill, Stroke::new(1.0, v.widgets.hovered.bg_stroke.color), StrokeKind::Inside);
    }
    paint(painter, egui::Rect::from_center_size(rect.center_top() + vec2(0.0, 15.0), vec2(22.0, 22.0)), icon, icon_colour);
    painter.text(rect.center_bottom() - vec2(0.0, 4.0), Align2::CENTER_BOTTOM, label, font, text);
    let tip = why.unwrap_or(tip);
    r.on_hover_text(tip)
}

/// A small button that is only its icon; `name` is what it is called to a screen reader.
pub fn icon_button(ui: &mut egui::Ui, icon: Icon, name: &str, enabled: bool) -> egui::Response {
    let (rect, r) = ui.allocate_exact_size(vec2(22.0, 20.0), if enabled { Sense::click() } else { Sense::hover() });
    r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, enabled, name));
    let v = ui.visuals();
    let colour = if enabled { v.text_color() } else { v.weak_text_color().gamma_multiply(0.6) };
    if enabled && (r.hovered() || r.has_focus()) {
        ui.painter().rect_filled(rect, 4.0, v.widgets.hovered.weak_bg_fill);
    }
    paint(ui.painter(), rect.shrink(2.0), icon, colour);
    r
}

/// The groups side by side, each with its name under it. `why` says why a button cannot be used.
pub fn show_groups(ui: &mut egui::Ui, groups: &[Group], why: &dyn Fn(&Act) -> Option<String>) -> Option<Act> {
    let mut asked = None;
    for g in groups {
        ui.vertical(|ui| {
            let row = ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 2.0;
                for button in &g.buttons {
                    let why = why(&button.act);
                    if big_button(ui, &button.label, button.icon, button.tip, why.as_deref(), None).clicked() {
                        asked = Some(button.act.clone());
                    }
                }
            });
            let width = row.response.rect.width();
            ui.allocate_ui_with_layout(vec2(width, 13.0), egui::Layout::top_down(egui::Align::Center), |ui| ui.label(RichText::new(g.name).size(10.5).weak()));
        });
        ui.separator();
    }
    asked
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::issue::NodePath;

    fn issue(severity: Severity, node: &str) -> CaseIssue {
        CaseIssue::new(severity, NodePath(node.into()), "")
    }

    #[test]
    fn every_tab_has_groups_with_names_of_their_own() {
        let plots = vec!["Drag coefficient monitor".to_string()];
        for t in Tab::ALL {
            let g = groups(t, &plots);
            assert!(!g.is_empty(), "{t:?}");
            let mut labels: Vec<&str> = g.iter().flat_map(|g| g.buttons.iter().map(|b| b.label.as_str())).collect();
            assert!(g.iter().all(|g| !g.buttons.is_empty()), "{t:?}");
            let n = labels.len();
            labels.sort();
            labels.dedup();
            assert_eq!(labels.len(), n, "{t:?}");
        }
        assert!(groups(Tab::Results, &plots).iter().any(|g| g.buttons.iter().any(|b| b.label == "Drag coefficient")));
    }

    #[test]
    fn issues_show_on_the_tab_of_their_node() {
        let issues = [issue(Severity::Warning, "meshes/Lattice"), issue(Severity::Error, "physics/Fluid"), issue(Severity::Warning, "regions/Wind tunnel")];
        assert_eq!(worst(&issues, Tab::Mesh), Some(Severity::Warning));
        assert_eq!(worst(&issues, Tab::Physics), Some(Severity::Error));
        assert_eq!(worst(&issues, Tab::Solve), None);
        assert_eq!(dot(&issues, Tab::Geometry), Some(crate::preflight::OK));
        assert_eq!(dot(&issues, Tab::View), None);
        assert_eq!(tab_of_node("stopping/Flow-throughs"), Some(Tab::Solve));
    }
}
