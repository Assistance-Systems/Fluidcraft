// SPDX-License-Identifier: AGPL-3.0-or-later
//! Derived parts in Studio ("Derived parts" in STAR-CCM+): the tree folder's "New" menu, the
//! properties panel of a part (its shape, the scenes that use it, and values on it: a plot along
//! a line probe, the value at a point probe, the area-weighted mean on a surface), and a new
//! scene that shows a part. Any field scene draws on a derived part by naming it in a surfaces
//! picker, beside the walls.

use crate::app::field;
use crate::preflight::WARN;
use crate::scene_editor::Context;
use crate::quantity::Range;
use crate::tree::{Command, NodeId};
use crate::xyz::{Bind, AXES};
use eframe::egui::{self, RichText};
use egui_plot::{Line, Plot, PlotPoints};
use fluidcraft::case::{Case, Kind, SceneKind};
use fluidcraft_case::units::Dim;
use fluidcraft_case::scene::{Component, DerivedPart, FieldRef, PartShape, ThresholdMode};
use fluidcraft_post::FieldSet;
use serde_json::Value;
use std::sync::Arc;

/// What "New derived part" offers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NewPart {
    Plane,
    Grid,
    Isosurface,
    Threshold,
    Sphere,
    Box,
    Cylinder,
    Line,
    Point,
    File,
}

impl NewPart {
    pub const ALL: [NewPart; 10] =
        [NewPart::Plane, NewPart::Grid, NewPart::Isosurface, NewPart::Threshold, NewPart::Sphere, NewPart::Box, NewPart::Cylinder, NewPart::Line, NewPart::Point, NewPart::File];

    pub fn label(self) -> &'static str {
        match self {
            NewPart::Plane => "Plane section",
            NewPart::Grid => "Sample grid (resolution per axis)",
            NewPart::Isosurface => "Isosurface",
            NewPart::Threshold => "Threshold",
            NewPart::Sphere => "Sphere",
            NewPart::Box => "Box",
            NewPart::Cylinder => "Cylinder",
            NewPart::Line => "Line probe",
            NewPart::Point => "Point probe",
            NewPart::File => "Surface from STL file…",
        }
    }

    fn hint(self) -> &'static str {
        match self {
            NewPart::Plane => "A flat cut through the whole domain, or a row of parallel cuts",
            NewPart::Grid => "A rectangle with the number of points along each side set by you: even detail whatever the mesh, for pictures and values",
            NewPart::Isosurface => "Where a field has one value, e.g. Q-criterion for vortices",
            NewPart::Threshold => "The cells where a field lies between two values",
            NewPart::Sphere | NewPart::Box | NewPart::Cylinder => "A closed surface cut out of the mesh: show the flow on it, put arrows on it, seed streamlines from it",
            NewPart::Line => "Values along a straight line, as a plot",
            NewPart::Point => "The value at one point",
            NewPart::File => "Any shape: a surface read from an STL file, in metres",
        }
    }

    /// The part's shape placed around the part (`cx`): through its middle, about its size.
    pub fn shape(self, cx: &Context) -> PartShape {
        let c = cx.centre;
        let l = cx.size.max(1e-6);
        let q = if cx.catalog.iter().any(|i| i.name == "Q-criterion") { "Q-criterion" } else { "Velocity" };
        match self {
            NewPart::Plane => PartShape::Plane { origin: c, normal: [0.0, 0.0, 1.0], repeat: Default::default() },
            NewPart::Grid => {
                // across Z through the part's middle, over the domain (or around the part)
                let (lo, hi) = cx.domain.unwrap_or(([c[0] - 2.0 * l, c[1] - 1.5 * l, c[2]], [c[0] + 5.0 * l, c[1] + 1.5 * l, c[2]]));
                let (wx, wy) = (hi[0] - lo[0], hi[1] - lo[1]);
                let n = |w: f64| ((200.0 * w / wx.max(wy).max(1e-12)).round() as u32).clamp(2, 200);
                PartShape::Grid { origin: [lo[0], lo[1], c[2]], u: [wx, 0.0, 0.0], v: [0.0, wy, 0.0], resolution: [n(wx), n(wy)] }
            }
            NewPart::Isosurface => {
                let value = if q == "Q-criterion" { 0.25 * (cx.speed.max(1e-9) / l).powi(2) } else { cx.speed };
                PartShape::Isosurface { field: FieldRef::new(q), value, repeat: Default::default(), smooth_geometry: 0 }
            }
            NewPart::Threshold => {
                PartShape::Threshold { field: FieldRef::component("Velocity", Component::X), min: -10.0 * cx.speed.max(1e-9), max: 0.0, mode: Default::default() }
            }
            NewPart::Sphere => PartShape::Sphere { centre: c, radius: 0.75 * l },
            NewPart::Box => PartShape::Cuboid { min: [c[0] + 0.6 * l, c[1] - 0.4 * l, c[2] - 0.4 * l], max: [c[0] + 2.0 * l, c[1] + 0.4 * l, c[2] + 0.4 * l] },
            NewPart::Cylinder => PartShape::Cylinder { from: [c[0] - 0.75 * l, c[1], c[2]], to: [c[0] + 2.0 * l, c[1], c[2]], radius: 0.6 * l },
            NewPart::Line => PartShape::Line { from: [c[0] - 2.0 * l, c[1], c[2]], to: [c[0] + 4.0 * l, c[1], c[2]], points: 0 },
            NewPart::Point => PartShape::Point { at: [c[0] + 1.5 * l, c[1], c[2]] },
            NewPart::File => PartShape::Stl { path: Default::default(), scale: 1.0 },
        }
    }
}

/// The folder's "New derived part" menu.
pub fn new_menu(ui: &mut egui::Ui, out: &mut Vec<Command>) {
    for k in NewPart::ALL {
        if ui.button(k.label()).on_hover_text(k.hint()).clicked() {
            out.push(Command::NewDerivedPart(k));
            ui.close();
        }
    }
}

/// The names of the scenes that draw on part `name`.
pub fn used_by(case: &Case, name: &str) -> Vec<String> {
    case.scenes
        .iter()
        .filter(|s| match &s.kind {
            SceneKind::Field(f) => f.displayers.iter().any(|d| d.surface_names().contains(&name)),
            _ => false,
        })
        .map(|s| s.name.clone())
        .collect()
}

/// The properties panel's memory: the field the values are shown for, and the last values.
pub struct Panel {
    field: FieldRef,
    /// The key the values were made for, and the values (or why there are none).
    values: Option<(String, Result<Value, String>)>,
    /// Surfaces: values are made when asked for (it can take a moment on a large mesh).
    asked: Option<String>,
}

impl Default for Panel {
    fn default() -> Self {
        Panel { field: FieldRef::new("Velocity"), values: None, asked: None }
    }
}

/// What the properties panel asks Studio to do.
pub enum Asked {
    Nothing,
    /// Open this scene.
    Open(String),
    /// Make a new scene that shows the part.
    NewScene,
    /// Run these (a number of the part made to follow a parameter, or let go, with what else
    /// was asked on the same frame).
    Commands(Vec<Command>),
}

/// A point of the shape, field `shape.<field>` of the part's node (ƒx).
fn xyz(ui: &mut egui::Ui, p: &mut [f64; 3], speed: f64, bind: &mut Bind, field: &str) {
    crate::xyz::point_bound(ui, p, speed, Some(bind), &format!("shape.{field}"));
}

/// A length of the shape (a radius), above 0, field `shape.<field>` of the part's node (ƒx).
fn length(ui: &mut egui::Ui, v: &mut f64, step: f64, bind: &mut Bind, field: &str) {
    crate::app::in_row(ui, |ui| crate::xyz::number(ui, v, "m", Dim::LENGTH, step, Range::above(0.0), None, Some(bind), &format!("shape.{field}")));
}

/// The two in-plane axes of a grid across axis `k`: across X it spans Y and Z, across Y it spans
/// X and Z, across Z it spans X and Y.
fn spans(k: usize) -> (usize, usize) {
    match k {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    }
}

/// The axis a grid lies across when its sides run along two different axes.
fn grid_axis(u: &[f64; 3], v: &[f64; 3]) -> Option<usize> {
    match (crate::xyz::axis_of(u), crate::xyz::axis_of(v)) {
        (Some(a), Some(b)) if a != b => Some(3 - a - b),
        _ => None,
    }
}

/// A sample grid's settings. Across an axis it reads as "Across Z, at Z = …, X from … to …,
/// 200 points; Y from … to …, 100 points"; otherwise as a corner and two sides.
#[allow(clippy::too_many_arguments)]
fn grid_ui(ui: &mut egui::Ui, origin: &mut [f64; 3], u: &mut [f64; 3], v: &mut [f64; 3], res: &mut [u32; 2], cx: &Context, step: f64, bind: &mut Bind) {
    let axis = grid_axis(u, v);
    let max = fluidcraft_post::parts::MAX_GRID;
    field(ui, "Across");
    crate::app::in_row(ui, |ui| {
        for (k, name) in AXES.iter().enumerate() {
            let r = ui.selectable_label(axis == Some(k), format!("{name} axis")).on_hover_text(format!("a rectangle across the {name} axis, its sides along the other two"));
            if r.clicked() && axis != Some(k) {
                // keep the size, turn it to lie across k
                let (a, b) = spans(k);
                let (lu, lv) = (crate::xyz::len(u).max(step), crate::xyz::len(v).max(step));
                *u = [0.0; 3];
                *v = [0.0; 3];
                u[a] = lu;
                v[b] = lv;
                if let Some((lo, hi)) = cx.domain {
                    origin[a] = origin[a].clamp(lo[a], hi[a]);
                    origin[b] = origin[b].clamp(lo[b], hi[b]);
                }
            }
        }
        if ui.selectable_label(axis.is_none(), "Other").on_hover_text("any orientation: a corner and two sides").clicked() && axis.is_some() {
            *v = [v[0] + 0.3 * crate::xyz::len(v), v[1], v[2]];
        }
    });
    ui.end_row();
    match axis {
        Some(k) => {
            let (a, b) = if crate::xyz::axis_of(u) == Some(spans(k).0) { spans(k) } else { (spans(k).1, spans(k).0) };
            field(ui, &format!("At {}", AXES[k]));
            crate::app::in_row(ui, |ui| {
                crate::xyz::number(ui, &mut origin[k], "m", Dim::LENGTH, step, Range::ANY, Some(&format!("{} =", AXES[k])), Some(bind), &format!("shape.origin.{k}"))
            });
            ui.end_row();
            let [r0, r1] = res;
            for (side, ax, n) in [(&mut *u, a, r0), (&mut *v, b, r1)] {
                field(ui, &format!("{} range", AXES[ax]));
                crate::app::in_row(ui, |ui| {
                    let mut from = origin[ax];
                    let mut to = origin[ax] + side[ax];
                    let c1 = crate::xyz::number(ui, &mut from, "m", Dim::LENGTH, step, Range::ANY, Some("from"), None, "");
                    let c2 = crate::xyz::number(ui, &mut to, "m", Dim::LENGTH, step, Range::ANY, Some("to"), None, "");
                    if c1 || c2 {
                        origin[ax] = from;
                        side[ax] = to - from;
                    }
                });
                ui.end_row();
                field(ui, &format!("Points along {}", AXES[ax])).on_hover_text("the resolution along this side: points from one end to the other, ends included");
                crate::app::in_row(ui, |ui| {
                    crate::xyz::count(ui, n, 2, max, None);
                    let gap = side[ax].abs() / (*n).max(2).saturating_sub(1) as f64;
                    ui.weak(format!("every {}", crate::xyz::length(gap)));
                });
                ui.end_row();
            }
            if let Some((lo, hi)) = cx.domain {
                field(ui, "");
                if ui.button("Cover the whole domain").on_hover_text(format!("{} and {} from the domain's smallest to largest value, same spacing", AXES[a], AXES[b])).clicked() {
                    let [r0, r1] = &mut *res;
                    for (side, ax, n) in [(&mut *u, a, r0), (&mut *v, b, r1)] {
                        let gap = side[ax].abs() / (*n).max(2).saturating_sub(1) as f64;
                        origin[ax] = lo[ax];
                        side[ax] = hi[ax] - lo[ax];
                        if gap > 0.0 {
                            *n = ((side[ax] / gap).round() as u32 + 1).clamp(2, max);
                        }
                    }
                }
                ui.end_row();
            }
        }
        None => {
            field(ui, "Corner");
            xyz(ui, origin, step, bind, "origin");
            ui.end_row();
            field(ui, "First side");
            crate::xyz::vector_bound(ui, u, step, " m", Some(bind), "shape.u");
            ui.end_row();
            field(ui, "Second side");
            crate::xyz::vector_bound(ui, v, step, " m", Some(bind), "shape.v");
            ui.end_row();
            field(ui, "Points per side");
            crate::app::in_row(ui, |ui| {
                crate::xyz::count(ui, &mut res[0], 2, max, Some("first"));
                crate::xyz::count(ui, &mut res[1], 2, max, Some("second"));
            });
            ui.end_row();
        }
    }
    field(ui, "Points in all");
    let total = res[0].clamp(2, max) as u64 * res[1].clamp(2, max) as u64;
    let r = ui.label(format!("{} × {} = {}", res[0], res[1], total));
    if total > 1_000_000 {
        r.on_hover_text("a million points or more take a moment to sample");
    }
    ui.end_row();
}

/// The unit the values of field `f` are in, from the catalog.
fn unit_of(f: &FieldRef, cx: &Context) -> String {
    cx.catalog.iter().find(|i| i.name == f.name).map_or(String::new(), |i| i.unit.clone())
}

/// The shape's settings. Changes go straight into `shape`; Studio makes the undo point. Its
/// places and sizes may follow parameters (ƒx, through `bind`).
fn shape_ui(ui: &mut egui::Ui, shape: &mut PartShape, cx: &Context, bind: &mut Bind) {
    let step = 0.01 * cx.size.max(1e-6);
    match shape {
        PartShape::Plane { origin, normal, repeat } => {
            crate::xyz::plane_bound(ui, origin, normal, step, Some(bind), "shape.origin", "shape.normal");
            crate::xyz::repeat(ui, repeat, origin, normal, step);
        }
        PartShape::Grid { origin, u, v, resolution } => grid_ui(ui, origin, u, v, resolution, cx, step, bind),
        PartShape::Isosurface { field: f, value, repeat, smooth_geometry } => {
            field(ui, "Field");
            crate::scene_editor::field_picker(ui, "part_iso_field", f, cx, false, true);
            ui.end_row();
            field(ui, "Value");
            let unit = unit_of(f, cx);
            let speed = 0.01 * value.abs().max(1e-6);
            crate::app::in_row(ui, |ui| crate::xyz::number_in_unit(ui, value, &unit, speed, None));
            ui.end_row();
            crate::xyz::values(ui, repeat, *value, &unit, speed);
            field(ui, "Smooth geometry").on_hover_text("Rounds of smoothing of the surface's shape (Taubin: it does not shrink). 0 = as the mesh gives it.");
            ui.add(egui::DragValue::new(smooth_geometry).range(0..=50).speed(0.2).suffix(" rounds"));
            ui.end_row();
        }
        PartShape::Threshold { field: f, min, max, mode } => {
            field(ui, "Field");
            crate::scene_editor::field_picker(ui, "part_threshold_field", f, cx, false, true);
            ui.end_row();
            field(ui, "Keep cells");
            egui::ComboBox::from_id_salt("threshold_mode").selected_text(mode.label()).show_ui(ui, |ui| {
                for m in ThresholdMode::ALL {
                    ui.selectable_value(mode, m, m.label());
                }
            });
            ui.end_row();
            field(ui, "Min, max");
            crate::app::in_row(ui, |ui| {
                let s = 0.01 * min.abs().max(max.abs()).max(1e-6);
                let unit = unit_of(f, cx);
                ui.add_enabled_ui(*mode != ThresholdMode::Above, |ui| crate::xyz::number_in_unit(ui, min, &unit, s, Some("min")));
                ui.add_enabled_ui(*mode != ThresholdMode::Below, |ui| crate::xyz::number_in_unit(ui, max, &unit, s, Some("max")));
            });
            ui.end_row();
            if *mode != ThresholdMode::Above && *mode != ThresholdMode::Below && max < min {
                field(ui, "");
                ui.colored_label(WARN, "max is below min: no cell can lie between them");
                ui.end_row();
            }
        }
        PartShape::Sphere { centre, radius } => {
            field(ui, "Centre");
            xyz(ui, centre, step, bind, "centre");
            ui.end_row();
            field(ui, "Radius");
            length(ui, radius, step, bind, "radius");
            ui.end_row();
        }
        PartShape::Cuboid { min, max } => {
            field(ui, "From corner");
            xyz(ui, min, step, bind, "min");
            ui.end_row();
            field(ui, "To corner");
            xyz(ui, max, step, bind, "max");
            ui.end_row();
            if (0..3).any(|a| max[a] <= min[a]) {
                field(ui, "");
                ui.colored_label(WARN, "each number of the second corner must be larger than the first's");
                ui.end_row();
            }
        }
        PartShape::TurnedBox { centre, size, turn } => {
            field(ui, "Centre");
            xyz(ui, centre, step, bind, "centre");
            ui.end_row();
            field(ui, "Length, width, height");
            xyz(ui, size, step, bind, "size");
            ui.end_row();
            field(ui, "Turned from X towards Y");
            crate::app::in_row(ui, |ui| {
                crate::xyz::number(ui, turn, "", fluidcraft_case::units::Dim::NONE, 1.0, crate::quantity::Range::ANY, None, None, "");
                crate::app::unit_after(ui, "°");
            });
            ui.end_row();
        }
        PartShape::Cylinder { from, to, radius } => {
            field(ui, "From (end centre)");
            xyz(ui, from, step, bind, "from");
            ui.end_row();
            field(ui, "To (end centre)");
            xyz(ui, to, step, bind, "to");
            ui.end_row();
            field(ui, "Radius");
            length(ui, radius, step, bind, "radius");
            ui.end_row();
        }
        PartShape::Line { from, to, points } => {
            field(ui, "From");
            xyz(ui, from, step, bind, "from");
            ui.end_row();
            field(ui, "To");
            xyz(ui, to, step, bind, "to");
            ui.end_row();
            field(ui, "Along").on_hover_text("Lay the line along an axis through its own middle point");
            crate::app::in_row(ui, |ui| {
                let mid = [0.5 * (from[0] + to[0]), 0.5 * (from[1] + to[1]), 0.5 * (from[2] + to[2])];
                let along = crate::xyz::axis_of(&[to[0] - from[0], to[1] - from[1], to[2] - from[2]]);
                for (k, a) in AXES.iter().enumerate() {
                    let tip = match cx.domain {
                        Some(_) => format!("along {a} from one side of the domain to the other, through ({})", mid.map(crate::xyz::length).join(", ")),
                        None => format!("along {a}, same length, through ({})", mid.map(crate::xyz::length).join(", ")),
                    };
                    if ui.selectable_label(along == Some(k), format!("{a} axis")).on_hover_text(tip).clicked() {
                        let (lo, hi) = match cx.domain {
                            Some((lo, hi)) => (lo[k], hi[k]),
                            None => {
                                let half = 0.5 * crate::xyz::len(&[to[0] - from[0], to[1] - from[1], to[2] - from[2]]).max(step);
                                (mid[k] - half, mid[k] + half)
                            }
                        };
                        *from = mid;
                        *to = mid;
                        from[k] = lo;
                        to[k] = hi;
                    }
                }
            });
            ui.end_row();
            if let Some(k) = crate::xyz::axis_of(&[to[0] - from[0], to[1] - from[1], to[2] - from[2]]) {
                field(ui, "Length");
                ui.weak(format!("{} along {}", crate::xyz::length((to[k] - from[k]).abs()), AXES[k]));
                ui.end_row();
            }
            field(ui, "Points");
            crate::app::in_row(ui, |ui| {
                let mut auto = *points == 0;
                if ui.checkbox(&mut auto, "automatic").on_hover_text("200 points").changed() {
                    *points = if auto { 0 } else { 200 };
                }
                if !auto {
                    crate::xyz::count(ui, points, 2, 100_000, None);
                }
            });
            ui.end_row();
        }
        PartShape::Point { at } => {
            field(ui, "At");
            xyz(ui, at, step, bind, "at");
            ui.end_row();
        }
        PartShape::Stl { path, scale } => {
            field(ui, "File");
            crate::app::in_row(ui, |ui| {
                let shown = if path.as_os_str().is_empty() {
                    "(none)".to_string()
                } else {
                    path.file_name().map_or_else(|| path.display().to_string(), |f| f.to_string_lossy().into_owned())
                };
                ui.label(shown).on_hover_text(path.display().to_string());
                if ui.button("Choose…").clicked() {
                    if let Some(p) = rfd::FileDialog::new().add_filter("STL", &["stl", "STL"]).pick_file() {
                        *path = p;
                    }
                }
            });
            ui.end_row();
            field(ui, "Scale");
            crate::app::in_row(ui, |ui| {
                crate::xyz::number(ui, scale, "", Dim::NONE, 0.001, Range::between(1e-9, 1e9), Some("×"), None, "");
                ui.weak("(file units to metres)");
            });
            ui.end_row();
            if !path.as_os_str().is_empty() && !path.exists() {
                field(ui, "");
                ui.colored_label(WARN, "the file is not there");
                ui.end_row();
            }
        }
    }
}

/// The properties of derived part `part`. `set` is the latest solution, if any. Its places and
/// sizes may follow parameters (ƒx): binding and unbinding come back as commands.
pub fn props(ui: &mut egui::Ui, part: &mut DerivedPart, case: &Case, cx: &Context, set: Option<&Arc<FieldSet>>, panel: &mut Panel) -> Asked {
    let fx = crate::expr_input::Fx::of(case, &format!("derived_parts/{}", part.name));
    let mut out = vec![];
    let asked = part_props(ui, part, case, cx, set, panel, &mut Bind { fx: &fx, out: &mut out });
    if out.is_empty() {
        return asked;
    }
    match asked {
        Asked::Open(s) => out.push(Command::Open(NodeId::obj(Kind::Scene, &s))),
        Asked::NewScene => out.push(Command::ShowPartInScene(part.name.clone())),
        Asked::Commands(c) => out.extend(c),
        Asked::Nothing => {}
    }
    Asked::Commands(out)
}

#[allow(clippy::too_many_arguments)]
fn part_props(ui: &mut egui::Ui, part: &mut DerivedPart, case: &Case, cx: &Context, set: Option<&Arc<FieldSet>>, panel: &mut Panel, bind: &mut Bind) -> Asked {
    let mut asked = Asked::Nothing;
    egui::Grid::new("derived_part").num_columns(2).striped(true).spacing([12.0, 6.0]).show(ui, |ui| {
        field(ui, "Shape");
        ui.label(part.shape.label());
        ui.end_row();
        shape_ui(ui, &mut part.shape, cx, bind);
    });

    ui.add_space(6.0);
    ui.label(RichText::new("Shown in").strong());
    let users = used_by(case, &part.name);
    ui.horizontal_wrapped(|ui| {
        if users.is_empty() {
            ui.weak("no scene yet");
        }
        for s in &users {
            if ui.link(s).on_hover_text("open the scene").clicked() {
                asked = Asked::Open(s.clone());
            }
        }
    });
    if ui.button("Show in a new scene").on_hover_text("a scene with the part coloured by velocity; change the colours in the scene's displayer").clicked() {
        asked = Asked::NewScene;
    }
    ui.weak("Any field scene can draw on it: pick it in a displayer's Surfaces, arrows' surfaces or seeds.");

    ui.add_space(6.0);
    ui.separator();
    let title = match part.shape {
        PartShape::Line { .. } => "Values along the line",
        PartShape::Point { .. } => "Value at the point",
        _ => "Values on the surface",
    };
    ui.label(RichText::new(title).strong());
    crate::app::in_row(ui, |ui| {
        ui.label("Field");
        crate::scene_editor::field_picker(ui, "part_probe_field", &mut panel.field, cx, false, true);
    });
    let Some(set) = set else {
        ui.weak("Run the case to read values on it.");
        return asked;
    };
    // the field functions with the parameters they read: a new value of one makes the values stale
    let key = format!("{}|{:?}|{:?}|{:?}", set.revision, part, panel.field, fluidcraft_api::scenes::functions(case));
    let surface = part.shape.is_surface();
    if surface && panel.asked.as_deref() != Some(key.as_str()) {
        let stale = panel.values.as_ref().is_some_and(|(k, _)| *k != key);
        if ui.button(if stale { "Compute again" } else { "Compute area-weighted mean, min and max" }).clicked() {
            panel.asked = Some(key.clone());
        }
        if !stale {
            return asked;
        }
    }
    if panel.values.as_ref().is_none_or(|(k, _)| *k != key) && (!surface || panel.asked.as_deref() == Some(key.as_str())) {
        let v = fluidcraft_api::scenes::probe(case, set, &part.name, &panel.field);
        panel.values = Some((key.clone(), v));
    }
    let Some((_, v)) = &panel.values else { return asked };
    let v = match v {
        Ok(v) => v,
        Err(e) => {
            ui.colored_label(WARN, e);
            return asked;
        }
    };
    let unit = v["unit"].as_str().unwrap_or_default();
    let num = |x: &Value| x.as_f64().map_or_else(|| "–".to_string(), |x| format!("{} {unit}", fluidcraft_post::colormap::label(x)));
    if let Some(n) = v["note"].as_str() {
        ui.colored_label(WARN, n);
    }
    match part.shape {
        PartShape::Point { .. } => {
            ui.label(RichText::new(num(&v["value"])).size(18.0));
        }
        PartShape::Line { .. } => {
            let pts: Vec<[f64; 2]> = v["rows"].as_array().map(|r| r.iter().filter_map(|row| Some([row[0].as_f64()?, row[4].as_f64()?])).collect()).unwrap_or_default();
            crate::app::in_row(ui, |ui| {
                ui.label(format!("min {}", num(&v["min"])));
                ui.label(format!("max {}", num(&v["max"])));
            });
            let label = panel.field.label();
            Plot::new("line_probe")
                .grid_spacing(crate::plotview::GRID)
                .height(220.0)
                .allow_scroll(false)
                .allow_zoom(false)
                .x_axis_label("distance along the line [m]")
                .y_axis_label(if unit.is_empty() { label.clone() } else { format!("{label} [{unit}]") })
                .show(ui, |p| {
                    p.line(Line::new(label.clone(), PlotPoints::from(pts)));
                });
        }
        _ => {
            egui::Grid::new("part_values").num_columns(2).show(ui, |ui| {
                for (k, key) in [("Mean (area-weighted)", "mean"), ("Smallest", "min"), ("Largest", "max")] {
                    field(ui, k);
                    ui.label(num(&v[key]));
                    ui.end_row();
                }
                field(ui, "Area");
                ui.label(v["area_m2"].as_f64().map_or("–".to_string(), |a| crate::quantity::told(a, "m²")));
                ui.end_row();
            });
            if let Some(n) = v["notes"].as_array() {
                for n in n.iter().filter_map(|n| n.as_str()) {
                    ui.colored_label(WARN, n);
                }
            }
        }
    }
    asked
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::params::Parameter;

    /// The text painted by the panel of each part on its second frame, and what it asked for.
    fn drawn(case: &Case, name: &str) -> (Vec<String>, Vec<Command>) {
        fn walk(s: &egui::Shape, out: &mut Vec<String>) {
            match s {
                egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let ctx = egui::Context::default();
        let cx = Context {
            catalog: &[],
            surfaces: &[],
            parts: &[],
            centre: [0.0; 3],
            size: 1.0,
            speed: 10.0,
            domain: None,
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        let mut panel = Panel::default();
        let (mut text, mut asked) = (vec![], vec![]);
        for _ in 0..2 {
            let mut part = case.derived_parts.by_name(name).unwrap().clone();
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(700.0, 2000.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| {
                asked = match props(ui, &mut part, case, &cx, None, &mut panel) {
                    Asked::Commands(c) => c,
                    _ => vec![],
                };
            });
            text.clear();
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
            assert_eq!(&part, case.derived_parts.by_name(name).unwrap(), "drawing changed nothing");
        }
        (text, asked)
    }

    /// Every shape's panel draws its numbers with their units, without two widgets sharing an
    /// id; a number that follows a parameter shows its expression and what it comes to.
    #[test]
    fn every_shape_draws_and_a_bound_number_shows_its_expression() {
        let cx = Context {
            catalog: &[],
            surfaces: &[],
            parts: &[],
            centre: [0.0; 3],
            size: 1.0,
            speed: 10.0,
            domain: Some(([-1.0; 3], [3.0, 1.0, 1.0])),
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        let mut case = Case::default();
        for k in NewPart::ALL {
            case.derived_parts.add(DerivedPart::new(k.label(), k.shape(&cx)));
        }
        case.parameters.add(Parameter::new("r", "250 mm"));
        case.bindings.push(fluidcraft_case::params::Binding { node: "derived_parts/Sphere".into(), field: "shape.radius".into(), expression: "${r} * 2".into() });
        case.apply_bindings();
        for k in NewPart::ALL {
            let (text, asked) = drawn(&case, k.label());
            assert!(asked.is_empty(), "{}: drawing asked for {}", k.label(), asked.len());
            assert!(!text.iter().any(|t| t.contains("widget ID")), "{}: two widgets share an id: {text:?}", k.label());
            if !matches!(k, NewPart::Isosurface | NewPart::Threshold | NewPart::File) {
                assert!(text.iter().any(|t| t == "m"), "{}: lengths in metres: {text:?}", k.label());
            }
        }
        let (text, _) = drawn(&case, "Sphere");
        assert!(text.iter().any(|t| t == "${r} * 2") && text.iter().any(|t| t == "= 0.5 m"), "{text:?}");
        assert!(["X", "Y", "Z"].iter().all(|a| text.iter().any(|t| t == a)), "the centre's X, Y, Z: {text:?}");
    }

    /// Every row of every shape's panel ends in sight in the browser as it is when Studio starts.
    #[test]
    fn a_narrow_panel_shows_the_whole_of_every_shape() {
        let cx = Context {
            catalog: &[],
            surfaces: &[],
            parts: &[],
            centre: [12.345, -6.789, 1.234],
            size: 4.2,
            speed: 30.0,
            domain: Some(([-10.5; 3], [30.25; 3])),
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        let mut case = Case::default();
        for k in NewPart::ALL {
            case.derived_parts.add(DerivedPart::new(k.label(), k.shape(&cx)));
        }
        for k in NewPart::ALL {
            let mut panel = Panel::default();
            let mut part = case.derived_parts.by_name(k.label()).unwrap().clone();
            let past = crate::app::past_the_edge(|ui| drop(props(ui, &mut part, &case, &cx, None, &mut panel)));
            assert!(past.is_empty(), "{}: {past:#?}", k.label());
        }
    }
}
