// SPDX-License-Identifier: AGPL-3.0-or-later
//! The automated mesh in Studio: the plan's sizes with why each is what it is, each yours to
//! set (`value.set` on node "meshes/<name>"), to make follow a parameter (ƒx, `value.bind`) or
//! to hand back, and what to know before meshing (the checks of a generated mesh are in
//! [`crate::meshstatus::quality`]). The rows come from `fluidcraft_api::automesh`, so Studio,
//! the `mesh.plan`/`mesh.generate` commands and agents say the same thing. Every size is the
//! panel's one number field ([`crate::quantity::Num`]): "12 mm", "0.5 in" or "2 * ${h}".

use crate::expr_input::Fx;
use crate::preflight::WARN;
use crate::quantity::{in_unit, shown_unit, si_of, with_fx, Num, Range, Typed};
use crate::tree::Command;
use crate::viewport::Preview;
use eframe::egui;
use fluidcraft::case::{Case, MeshLength, MeshZone, SurfaceControl, SurfaceLayers, ZoneShape};
use fluidcraft_api::automesh::{length, PlanRow};
use fluidcraft_case::units::Dim;

/// Text for Studio's font, which has no superscript plus: y⁺ is shown as y+.
fn shown(s: &str) -> String {
    s.replace('⁺', "+")
}

/// The plan's rows and warnings, or why there is no plan.
pub type Plan = Result<Planned, String>;

/// What the panel shows of a plan.
#[derive(Clone, Debug)]
pub struct Planned {
    pub rows: Vec<PlanRow>,
    pub warnings: Vec<String>,
    /// The base and surface cell sizes, m: what a zone's cells are made from, and a surface
    /// control's.
    pub base: f64,
    pub surface: f64,
    /// The parts' largest extent, or the width of the passages when the fluid is inside them, m: the
    /// drag step of a zone's numbers comes from it.
    pub body_length: f64,
    /// The parts' surfaces, by the names surface controls cover them by ("Ball/Surface").
    pub surfaces: Vec<String>,
    /// The prism layers the mesh has.
    pub prism_layers: usize,
    /// The boxes the wake refinement is made of (m) and the axis they follow: what the geometry
    /// scene shows see-through while the mesh is selected.
    pub wake: Vec<([f64; 3], [f64; 3])>,
    pub wake_axis: usize,
    /// The refinements the physics zones ask for, listed greyed beside the mesh's own zones.
    pub linked: Vec<Linked>,
}

/// A refinement a physics zone asks for ("Refine the mesh here" on the zone), as the mesh's
/// panel lists it.
#[derive(Clone, Debug)]
pub struct Linked {
    /// The physics zone's name.
    pub name: String,
    /// What it gives and why, for its hover text.
    pub text: String,
}

impl Planned {
    fn of(p: &fluidcraft_api::automesh::MeshPlan) -> Planned {
        Planned {
            rows: fluidcraft_api::automesh::plan_rows(p),
            warnings: p.warnings(),
            base: p.base_size.value,
            surface: p.surface_size.value,
            body_length: p.body_length,
            surfaces: p.named().into_iter().map(|(_, n)| n.to_string()).collect(),
            prism_layers: p.prism_layers.value,
            wake: p.wake_boxes(),
            wake_axis: p.wake.direction.value.axis(),
            linked: p
                .physics_zones
                .iter()
                .map(|l| {
                    let why = match &l.size.source {
                        fluidcraft_case::Source::Auto { formula, .. } => format!("automatic: {formula}"),
                        fluidcraft_case::Source::User => "the cell size set on the zone".into(),
                    };
                    let h = l.zone.cell_size(p.base_size.value);
                    Linked { name: l.zone.name.clone(), text: format!("{}: cells of {} ({why}). Set it in the physics zone's Refine the mesh here", l.model, length(h)) }
                })
                .collect(),
        }
    }
}

#[derive(Default)]
pub struct Panel {
    /// The plan for the last key and mesh asked for, so the part file is read once per change.
    plan: Option<(String, String, Plan)>,
}

impl Panel {
    /// The plan of automated mesh `mesh` for `key` (whatever changes the plan); worked out
    /// again only when the key changes.
    pub fn plan(&mut self, key: &str, case: &Case, mesh: &str) -> Plan {
        if self.plan.as_ref().is_none_or(|(k, m, _)| k != key || m != mesh) {
            let p = fluidcraft_api::automesh::automated_case(case, Some(mesh)).and_then(|c| fluidcraft_api::fv::automated_plan(&c)).map(|p| Planned::of(&p));
            self.plan = Some((key.to_string(), mesh.to_string(), p));
        }
        self.plan.as_ref().map(|(_, _, p)| p.clone()).unwrap_or_else(|| Err(String::new()))
    }

    /// What the 3D views show see-through of automated mesh `mesh` while it is selected, in
    /// metres: its wake refinement, from the plan its panel last worked out (none before that,
    /// or when the wake refinement is off).
    pub fn preview(&self, mesh: &str) -> Option<Preview> {
        let Some((_, m, Ok(p))) = &self.plan else { return None };
        (m == mesh && !p.wake.is_empty()).then(|| Preview::stack(&p.wake, p.wake_axis))
    }
}

/// A change the automated mesh's rows ask for, by field: the value typed, as `value.set` takes
/// it (text with its unit), or `None` to hand the value back to FluidCraft (`value.reset`).
pub type Change = (&'static str, Option<serde_json::Value>);

/// The unit a row is shown and typed in: the field's own, or for a size that may be a share of
/// the base size, "% of base".
fn unit_of(field: &str) -> &'static str {
    match field {
        "base_size" | "wake_size" => "m",
        "surface_size" | "min_surface_size" | "first_layer" | "total_thickness" => "mm",
        _ => "",
    }
}

/// The panel key the automated mesh's "More settings" is remembered under.
pub const PANEL: &str = "Automated mesh";

/// The rows behind "More settings": the growth rate and the prism layers' own numbers (the
/// target y+, first layer, layer ratio and total thickness). The sizes, the wake and the
/// number of layers are everyday ones.
pub const ADVANCED: [(&str, &str); 5] =
    [("growth", "Growth rate"), ("y_plus", "Target y+"), ("first_layer", "First layer thickness"), ("prism_ratio", "Prism layer ratio"), ("total_thickness", "Prism layer total thickness")];

fn is_advanced(field: &str) -> bool {
    ADVANCED.iter().any(|(f, _)| *f == field)
}

/// The wake rows that only count while the wake refinement is on.
const WAKE_SHAPE: [&str; 4] = ["wake_direction", "wake_length", "wake_spread", "wake_size"];

/// Settings with dedicated controls that cannot be bound to a numeric expression.
const WORDS: [&str; 4] = ["mesher", "adaptive_quality", "wake", "wake_direction"];

/// A row's own widget instead of a number box: the three meshers, On and Off for the wake
/// refinement, the six axis directions for its direction, with "Auto" or "set by you" after
/// them. True when it drew one.
fn word_row(ui: &mut egui::Ui, r: &PlanRow, explain: &str, out: &mut Vec<Change>) -> bool {
    let now = r.word.as_deref().unwrap_or("");
    let options: Vec<(String, String)> = match r.field {
        "adaptive_quality" => {
            let mut enabled = now == "on";
            if ui.checkbox(&mut enabled, "Enabled").on_hover_text(explain).changed() {
                out.push((r.field, enabled.then_some(serde_json::json!(true))));
            }
            return true;
        }
        "mesher" => fluidcraft_case::setup::Mesher::ALL.iter().map(|m| (m.word().to_string(), m.label().to_string())).collect(),
        "wake" => vec![("on".into(), "On".into()), ("off".into(), "Off".into())],
        "wake_direction" => fluidcraft_case::setup::AxisDirection::ALL
            .iter()
            .filter_map(|d| Some((serde_json::to_value(d).ok()?.as_str()?.to_string(), d.label().to_string())))
            .collect(),
        _ => return false,
    };
    for (word, label) in options {
        if ui.selectable_label(now == word, label).clicked() && now != word {
            out.push((r.field, Some(serde_json::json!(word))));
        }
    }
    match crate::quantity::source(ui, r.auto, explain) {
        Some(Typed::Reset) => out.push((r.field, None)),
        // FluidCraft's choice, as yours
        Some(Typed::Keep) if !now.is_empty() => out.push((r.field, Some(serde_json::json!(now)))),
        _ => {}
    }
    true
}

/// The values a row takes, as `value.set` checks them.
fn range_of(field: &str) -> Range {
    match field {
        "growth" => Range::between(1.05, 2.0),
        // (off at 0)
        "curvature" => Range::between(0.0, 200.0),
        "proximity" => Range::between(0.0, 50.0),
        "prism_ratio" => Range::between(1.0, 2.0),
        "prism_layers" => Range::between(0.0, 50.0),
        "wake_length" => Range::above_to(0.0, 100.0),
        "wake_spread" => Range::between(0.0, 60.0),
        _ => Range::above(0.0),
    }
}

/// The numbers of automated mesh `mesh` that may follow parameters (ƒx): its sizes, also those
/// FluidCraft chooses now.
pub fn fx_of(case: &Case, mesh: &str) -> Fx {
    let numbers = fluidcraft_api::values::MESH_FIELDS.iter().filter(|f| !WORDS.contains(f));
    Fx::of(case, &format!("meshes/{mesh}")).also(numbers.map(|f| binding_field(f, false)))
}

/// The field of the mesh's node that row `field` keeps its number in, as `value.bind` names it:
/// a size as a length (`controls.surface_size.metres`) or, when `share`, as a share of the base
/// size (`controls.surface_size.percent_of_base`).
pub fn binding_field(field: &str, share: bool) -> String {
    match field {
        "base_size" | "prism_layers" => field.to_string(),
        "surface_size" | "min_surface_size" | "wake_size" | "total_thickness" => format!("controls.{field}.{}", if share { "percent_of_base" } else { "metres" }),
        "wake_length" => "controls.wake.length".into(),
        "wake_spread" => "controls.wake.spread_angle".into(),
        f => format!("controls.{f}"),
    }
}

/// A text box that hands over what was typed once the user is done (Enter, Tab or a click
/// elsewhere); Esc puts the old text back.
fn typed(ui: &mut egui::Ui, id: egui::Id, shown: &str, width: f32) -> Option<String> {
    let mut buf = ui.data_mut(|d| d.get_temp::<String>(id)).unwrap_or_else(|| shown.to_string());
    let r = ui.add(egui::TextEdit::singleline(&mut buf).id(id).desired_width(width));
    if r.has_focus() {
        ui.data_mut(|d| d.insert_temp(id, buf));
        return None;
    }
    ui.data_mut(|d| d.remove::<String>(id));
    let done = r.lost_focus() && !ui.input(|i| i.key_pressed(egui::Key::Escape));
    (done && buf.trim() != shown.trim() && !buf.trim().is_empty()).then(|| buf.trim().replace(',', "."))
}

/// The automated mesh's sizes and prism layers as rows of the properties grid, as `value.list`
/// has them for node "meshes/<mesh>": each "Auto" or "set by you" (with Reset), why it is what
/// it is on hover, and a box to type a value of your own, or an expression of the parameters to
/// follow (`fx` is the mesh node's; `value.bind` goes to `binds`). The surface and wake cell
/// sizes and the layers' total thickness switch between a length and a share of the base size
/// ("% of base"), which follows the base size; a length typed into a share is taken as one.
pub fn value_rows(ui: &mut egui::Ui, mesh: &str, plan: &Plan, fx: &Fx, more: &mut bool, out: &mut Vec<Change>, binds: &mut Vec<Command>) {
    let rows = match plan {
        Ok(p) => &p.rows,
        Err(e) => {
            if !e.is_empty() {
                crate::app::field(ui, "Sizes");
                ui.colored_label(WARN, shown(e));
                ui.end_row();
            }
            return;
        }
    };
    let trimmed = rows.iter().any(|r| r.field == "mesher" && r.word.as_deref() == Some(fluidcraft_case::setup::Mesher::Trimmed.word()));
    let wake_off = rows.iter().any(|r| r.field == "wake" && r.word.as_deref() == Some("off"));
    // the everyday rows, then "More settings", then the advanced ones (those you set stay shown)
    let (advanced, basic): (Vec<&_>, Vec<&_>) = rows.iter().partition(|r| is_advanced(r.field));
    let (shown_adv, hidden) = crate::more::split(&advanced, *more, |r| !r.auto);
    let mut order: Vec<Option<&_>> = basic.into_iter().map(Some).collect();
    if !advanced.is_empty() {
        order.push(None);
        order.extend(shown_adv.into_iter().map(Some));
    }
    for item in order {
        let Some(r) = item else {
            crate::more::row(ui, more, if *more { advanced.len() } else { hidden });
            continue;
        };
        if r.field == "adaptive_quality" && !trimmed {
            continue;
        }
        // the wake's direction, length, spread and cells count only while it is on
        if wake_off && WAKE_SHAPE.contains(&r.field) {
            continue;
        }
        let explain = shown(&r.explain);
        crate::app::field(ui, r.label).on_hover_text(&explain);
        crate::app::in_row(ui, |ui| {
            if word_row(ui, r, &explain, out) {
                return;
            }
            let id = egui::Id::unique(("automesh value", mesh, r.field));
            let unit = unit_of(r.field);
            // a size that may be a share of the base size: shown as one when you gave it so,
            // or when you switched it there
            let share = r.percent_of_base;
            let percent = share.is_some() && ui.data_mut(|d| d.get_temp::<bool>(id.with("percent"))).unwrap_or(r.relative);
            let (si, given_in) = match (percent, share) {
                (true, Some(pc)) => (si_of(pc, "%"), "%"),
                _ => (r.value, unit),
            };
            // the number follows an expression in the form the mesh keeps it in (a length, or a
            // share of the base size): ƒx where the row shows it so
            let kept_share = r.relative && !r.auto;
            let path = binding_field(r.field, kept_share);
            let fx = (share.is_none() || percent == kept_share).then_some(fx);
            let dim = if unit.is_empty() || percent { Dim::NONE } else { Dim::LENGTH };
            let o = with_fx(ui, fx, &path, if percent { "" } else { unit }, binds, |values| {
                let n = Num::new(id, Some(si), given_in, dim).range(range_of(r.field)).follows(values).width(70.0).source(r.auto);
                let n = if r.field == "prism_layers" { n.whole() } else { n };
                match share {
                    // the unit picker shows the unit
                    Some(_) if percent => n.no_unit().or_kind(Dim::LENGTH),
                    Some(_) => n.no_unit(),
                    None => n.drag(0.0),
                }
            });
            // the wake's length and spread are plain numbers, typed as they are shown
            let word = match r.field {
                "curvature" => "points per circle",
                "proximity" => "cells per gap",
                "wake_length" => "part lengths",
                "wake_spread" => "°",
                _ => "",
            };
            if !word.is_empty() {
                ui.weak(word);
            }
            let mut asked = o.and_then(|o| o.typed);
            if let Some(pc) = share {
                let (m, p) = (ui.selectable_label(!percent, shown_unit(unit_of(r.field), Dim::LENGTH)), ui.selectable_label(percent, "% of base"));
                let p = p.on_hover_text("As a share of the base size, it follows the base size when that changes");
                let to = if m.clicked() && percent { Some(false) } else if p.clicked() && !percent { Some(true) } else { None };
                if let Some(to) = to {
                    ui.data_mut(|d| d.insert_temp(id.with("percent"), to));
                    // a size you set keeps its value and is kept the new way
                    if !r.auto {
                        out.push((r.field, Some(serde_json::json!(if to { format!("{pc} %") } else { format!("{} m", r.value) }))));
                    }
                }
            }
            if !fx.is_some_and(|f| f.is_bound(&path)) {
                // the expression box says where it comes from when it follows one
                asked = crate::quantity::source(ui, r.auto, &explain).or(asked);
            }
            // FluidCraft's value, as yours: as value.set takes the row's values
            // (curvature and gap refinement are off at 0: turning one on starts from 36 points per circle, 2 cells per gap)
            let keep = || match r.field {
                "prism_layers" => serde_json::json!(r.value.round() as i64),
                "curvature" if r.value <= 0.0 => serde_json::json!(36),
                "proximity" if r.value <= 0.0 => serde_json::json!(2),
                _ => serde_json::json!(r.value),
            };
            match asked {
                Some(Typed::Reset) => out.push((r.field, None)),
                Some(Typed::Keep) => out.push((r.field, Some(keep()))),
                Some(Typed::Value(v)) if percent => out.push((r.field, Some(serde_json::json!(format!("{} %", in_unit(v, "%")))))),
                Some(Typed::Value(v)) if r.field == "prism_layers" => out.push((r.field, Some(serde_json::json!(v.round() as i64)))),
                Some(Typed::Value(v)) => out.push((r.field, Some(serde_json::json!(v)))),
                // a length typed into a share: kept as a length from now on
                Some(Typed::Other(q)) => {
                    ui.data_mut(|d| d.insert_temp(id.with("percent"), false));
                    out.push((r.field, Some(serde_json::json!(q.si))));
                }
                _ => {}
            }
        });
        ui.end_row();
    }
}

/// What to know before meshing (the mesh panel shows the checks of a generated mesh instead).
pub fn report_ui(ui: &mut egui::Ui, plan: &Plan) {
    if let Ok(p) = plan {
        for w in &p.warnings {
            ui.colored_label(WARN, shown(w));
        }
    }
}

/// The automated mesh's refinement zones (volumetric controls) as a row of its properties grid:
/// their names (each is a node under the mesh in the tree, with its own panel), those the physics
/// zones of `plan` ask for, greyed, and a button that adds one; true when it was pressed.
pub fn zones_row(ui: &mut egui::Ui, zones: &[MeshZone], plan: &Plan) -> bool {
    crate::app::field(ui, "Refinement zones").on_hover_text("Spheres, boxes or cylinders with cells of their own size; each is a node under the mesh in the tree");
    let linked = plan.as_ref().map_or(&[][..], |p| p.linked.as_slice());
    let add = crate::app::in_row(ui, |ui| {
        if zones.is_empty() && linked.is_empty() {
            ui.weak("none");
        } else if !zones.is_empty() {
            ui.label(zones.iter().map(|z| z.name.as_str()).collect::<Vec<_>>().join(", "));
        }
        for l in linked {
            ui.weak(format!("from physics zone {}", l.name)).on_hover_text(&l.text);
        }
        ui.button("New refinement zone")
            .on_hover_text("A ball at the parts with cells of its own size, where the flow needs finer cells than the surface and wake get: a nose, a gap, a jet, a propeller")
            .clicked()
    })
    .inner;
    ui.end_row();
    add
}

/// A point (or, with `direction`, a direction) along X, Y and Z as a row of the properties grid,
/// each number typed or dragged by its letter by `step` a point; true when one changed.
fn xyz_row(ui: &mut egui::Ui, label: &str, v: &mut [f64; 3], step: f64, direction: bool) -> bool {
    crate::app::field(ui, label);
    let changed = if direction { crate::xyz::vector(ui, v, 0.01, "") } else { crate::xyz::point(ui, v, step) };
    ui.end_row();
    changed
}

/// A length of a zone in metres (above 0, at most 10 km) as a row of the properties grid, typed
/// or dragged by its unit by `step` a point; true when it changed.
fn length_row(ui: &mut egui::Ui, label: &str, v: &mut f64, step: f64) -> bool {
    crate::app::field(ui, label);
    let changed = crate::app::in_row(ui, |ui| crate::xyz::number(ui, v, "m", Dim::LENGTH, step, Range::above_to(0.0, 1e4), None, None, "")).inner;
    ui.end_row();
    changed
}

/// How far a box is turned, in degrees, as a row of the properties grid; true when it changed.
fn turn_row(ui: &mut egui::Ui, turn: &mut f64) -> bool {
    crate::app::field(ui, "Turned from X towards Y");
    let changed = crate::app::in_row(ui, |ui| {
        let changed = crate::xyz::number(ui, turn, "", Dim::NONE, 1.0, Range::ANY, None, None, "");
        crate::app::unit_after(ui, "°");
        changed
    });
    ui.end_row();
    changed.inner
}

/// The settings of refinement zone `z` as rows of the properties grid, each change handed back
/// as the fields of a `mesh.zone.set`: its name; its shape (a sphere, a box, a turned box or a cylinder,
/// switched in the same place) with its centre or corners along X, Y and Z and its sizes, in
/// metres; and the cell size inside, with the size its cells come out at.
pub fn zone_rows(ui: &mut egui::Ui, mesh: &str, z: &MeshZone, plan: &Plan, out: &mut Vec<serde_json::Value>) {
    let planned = plan.as_ref().ok();
    let id = egui::Id::unique(("refinement zone", mesh, &z.name));
    crate::app::field(ui, "Name");
    if let Some(t) = typed(ui, id.with("name"), &z.name, 160.0) {
        out.push(serde_json::json!({"rename": t}));
    }
    ui.end_row();
    crate::app::field(ui, "Shape");
    crate::app::in_row(ui, |ui| {
        let now = match z.shape {
            ZoneShape::Sphere { .. } => "sphere",
            ZoneShape::Box { .. } => "box",
            ZoneShape::Cylinder { .. } => "cylinder",
            ZoneShape::TurnedBox { .. } => "turned_box",
        };
        for (kind, label) in [("sphere", "Sphere"), ("box", "Box"), ("turned_box", "Turned box"), ("cylinder", "Cylinder")] {
            let r = ui.selectable_label(now == kind, label);
            let r = match kind {
                "cylinder" => r.on_hover_text("a disk or a tube around an axis: a propeller, a rotor, a jet"),
                "turned_box" => r.on_hover_text("a box turned about the vertical: along a street that runs at a slant"),
                _ => r,
            };
            if r.clicked() && now != kind {
                out.push(serde_json::json!({"shape": kind}));
            }
        }
    });
    ui.end_row();
    // where it is and how large, each number typed or dragged
    let step = planned.map_or(1e-3, |p| p.body_length / 200.0);
    let mut shape = z.shape.clone();
    let changed = match &mut shape {
        ZoneShape::Sphere { centre, radius } => xyz_row(ui, "Centre", centre, step, false) | length_row(ui, "Radius", radius, step),
        ZoneShape::Box { min, max } => xyz_row(ui, "From corner", min, step, false) | xyz_row(ui, "To corner", max, step, false),
        ZoneShape::TurnedBox { centre, size, turn } => {
            xyz_row(ui, "Centre", centre, step, false) | xyz_row(ui, "Length, width, height", size, step, false) | turn_row(ui, turn)
        }
        ZoneShape::Cylinder { centre, axis, radius, length } => {
            xyz_row(ui, "Centre", centre, step, false)
                | xyz_row(ui, "Axis direction", axis, step, true)
                | length_row(ui, "Radius", radius, step)
                | length_row(ui, "Length along the axis", length, step)
        }
    };
    if changed {
        out.push(serde_json::json!({"shape": shape}));
    }
    crate::app::field(ui, "Cell size inside");
    crate::app::in_row(ui, |ui| {
        let n = Num::new(id.with("size"), Some(z.size), "mm", Dim::LENGTH).range(Range::above_to(0.0, 1e4)).width(70.0).drag(0.0);
        if let Some(Typed::Value(v)) = n.show(ui).typed {
            out.push(serde_json::json!({"size": v}));
        }
        if let Some(p) = planned {
            let h = z.cell_size(p.base);
            let n = (z.volume() / h.powi(3)).round();
            ui.weak(format!("cells of {}, about {} of them", length(h), crate::meshstatus::count(n as usize, true)))
                .on_hover_text("The base size halved until it is at most the size asked; outside the zone the cells grow back to the base size at the growth rate");
        }
    });
    ui.end_row();
    if let Some(e) = z.problem() {
        crate::app::field(ui, "");
        ui.colored_label(WARN, e);
        ui.end_row();
    }
}

/// The settings of surface control `c` as rows of the properties grid, each change handed back
/// as the fields of a `mesh.control.set`: its name; the part surfaces it covers (a box each, and
/// any pattern with `*` as it was typed, with Remove); its cell size, the mesh's surface cell size
/// or its own (in mm, or as a share of the base size that follows it); and its prism layers, as
/// the mesh has them or none.
pub fn control_rows(ui: &mut egui::Ui, mesh: &str, c: &SurfaceControl, plan: &Plan, out: &mut Vec<serde_json::Value>) {
    let planned = plan.as_ref().ok();
    let id = egui::Id::unique(("surface control", mesh, &c.name));
    crate::app::field(ui, "Name");
    if let Some(t) = typed(ui, id.with("name"), &c.name, 160.0) {
        out.push(serde_json::json!({"rename": t}));
    }
    ui.end_row();

    // the surfaces: one box each; a pattern covers what it matches
    crate::app::field(ui, "Surfaces").on_hover_text("The part surfaces it is for. Where two controls cover a surface, the later one counts");
    ui.vertical(|ui| {
        let all = planned.map_or(&[][..], |p| p.surfaces.as_slice());
        let patterns: Vec<&String> = c.surfaces.iter().filter(|p| !all.contains(p)).collect();
        for s in all {
            let named = c.surfaces.contains(s);
            let by = patterns.iter().find(|p| fluidcraft_case::setup::surface_matches(p, s));
            let mut on = named || by.is_some();
            let r = ui.add_enabled(by.is_none() || named, egui::Checkbox::new(&mut on, s.as_str()));
            let r = match by {
                Some(p) => r.on_disabled_hover_text(format!("covered by \"{p}\"")),
                None => r,
            };
            if r.changed() {
                let mut list = c.surfaces.clone();
                if on {
                    list.push(s.clone());
                } else {
                    list.retain(|x| x != s);
                }
                out.push(serde_json::json!({"surfaces": list}));
            }
        }
        for p in patterns {
            crate::app::in_row(ui, |ui| {
                ui.label(p.as_str()).on_hover_text("a pattern: * stands for any run of characters");
                if ui.small_button("Remove").clicked() {
                    out.push(serde_json::json!({"surfaces": c.surfaces.iter().filter(|x| *x != p).collect::<Vec<_>>()}));
                }
            });
        }
        if all.is_empty() && c.surfaces.is_empty() {
            ui.weak("the parts' surfaces show once the mesh can be planned");
        }
    });
    ui.end_row();

    // the cell size: the mesh's, or its own
    let (base, surface) = planned.map_or((0.0, 0.0), |p| (p.base, p.surface));
    crate::app::field(ui, "Cell size").on_hover_text("The cell size on its surfaces; the mesh's surface cell size unless you give one");
    crate::app::in_row(ui, |ui| {
        let same = c.size.is_none();
        let mesh_size = if surface > 0.0 { format!("Same as the mesh ({})", length(surface)) } else { "Same as the mesh".to_string() };
        if ui.selectable_label(same, mesh_size).clicked() && !same {
            out.push(serde_json::json!({"size": "same"}));
        }
        if ui.selectable_label(!same, "Own").on_hover_text("A cell size of its own, finer or coarser than the mesh's").clicked() && same && surface > 0.0 {
            out.push(serde_json::json!({"size": format!("{surface} m")}));
        }
        let Some(size) = c.size else { return };
        let (si, unit) = match size {
            MeshLength::PercentOfBase(pc) => (si_of(pc, "%"), "%"),
            MeshLength::Metres(m) => (m, "mm"),
        };
        // a length typed into a share is taken as one
        let n = Num::new(id.with("size"), Some(si), unit, if unit == "%" { Dim::NONE } else { Dim::LENGTH }).range(Range::above(0.0)).width(60.0).no_unit();
        let n = if unit == "%" { n.or_kind(Dim::LENGTH) } else { n };
        match n.show(ui).typed {
            Some(Typed::Value(v)) if unit == "%" => out.push(serde_json::json!({"size": format!("{} %", in_unit(v, "%"))})),
            Some(Typed::Value(v)) => out.push(serde_json::json!({"size": format!("{v} m")})),
            Some(Typed::Other(q)) => out.push(serde_json::json!({"size": format!("{} m", q.si)})),
            _ => {}
        }
        // a length, or a share of the base size that follows it
        let (m, p) = (ui.selectable_label(unit == "mm", shown_unit("mm", Dim::LENGTH)), ui.selectable_label(unit == "%", "% of base"));
        let p = p.on_hover_text("As a share of the base size, it follows the base size when that changes");
        if m.clicked() && unit == "%" && base > 0.0 {
            out.push(serde_json::json!({"size": format!("{} m", size.metres(base))}));
        }
        if p.clicked() && unit == "mm" && base > 0.0 {
            out.push(serde_json::json!({"size": format!("{} %", 100.0 * size.metres(base) / base)}));
        }
        if unit == "%" && base > 0.0 {
            ui.weak(format!("= {}", length(size.metres(base))));
        }
    });
    ui.end_row();

    // the prism layers: as the mesh has them, or none
    crate::app::field(ui, "Prism layers").on_hover_text("Prism layers on its surfaces: as the mesh has them, or none (where the boundary layer does not matter)");
    crate::app::in_row(ui, |ui| {
        let n = planned.map(|p| p.prism_layers);
        let same = match n {
            Some(0) => "Same as the mesh (none)".to_string(),
            Some(n) => format!("Same as the mesh ({n})"),
            None => "Same as the mesh".to_string(),
        };
        for (v, text) in [(SurfaceLayers::Same, same), (SurfaceLayers::Off, "Off".to_string())] {
            if ui.selectable_label(c.prism_layers == v, text).clicked() && c.prism_layers != v {
                out.push(serde_json::json!({"prism_layers": v}));
            }
        }
    });
    ui.end_row();

    // what to know about it
    if let Some(p) = planned {
        let mine = format!("surface control \"{}\"", c.name);
        for w in p.warnings.iter().filter(|w| w.starts_with(&mine)) {
            crate::app::field(ui, "");
            ui.colored_label(WARN, shown(w));
            ui.end_row();
        }
    }
}

/// The mesh panel's row of surface controls: their names, and a button that adds one.
pub fn controls_row(ui: &mut egui::Ui, controls: &[SurfaceControl]) -> bool {
    crate::app::field(ui, "Surface controls").on_hover_text("Some surfaces with a cell size of their own, or no prism layers; each is a node under the mesh in the tree");
    let add = crate::app::in_row(ui, |ui| {
        if controls.is_empty() {
            ui.weak("none");
        } else {
            ui.label(controls.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "));
        }
        ui.button("New surface control").on_hover_text("Give some surfaces of the parts a cell size of their own, or no prism layers").clicked()
    })
    .inner;
    ui.end_row();
    add
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// The sizes of an automated mesh: a size that follows a parameter shows its expression and
    /// what it comes to in its unit; the others have their ƒx button, also the automatic ones.
    /// The advanced rows sit behind "More settings": closed, they are not drawn and the row says
    /// how many are hidden; open, they are there; one you set yourself stays shown.
    #[test]
    fn advanced_rows_hide_behind_more_settings() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-automesh-more-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let stl = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
        let mut s = fluidcraft_api::Session::default();
        fn run(s: &mut fluidcraft_api::Session, id: &str, p: serde_json::Value) {
            fluidcraft_api::execute(s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
        }
        run(&mut s, "geometry.import", json!({"path": stl, "unit": "m"}));
        run(&mut s, "case.set", json!({"speed": 10.0, "out": dir.join("out")}));
        run(&mut s, "solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
        let drawn = |case: &Case, open: bool| {
            let plan = Panel::default().plan("key", case, "Automated mesh");
            let fx = fx_of(case, "Automated mesh");
            let ctx = egui::Context::default();
            let (mut changes, mut binds, mut more) = (vec![], vec![], open);
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(700.0, 1500.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| {
                egui::Grid::new("sizes").num_columns(2).show(ui, |ui| value_rows(ui, "Automated mesh", &plan, &fx, &mut more, &mut changes, &mut binds));
            });
            fn walk(s: &egui::Shape, out: &mut Vec<String>) {
                match s {
                    egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                    egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                    _ => {}
                }
            }
            let mut text = vec![];
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
            text
        };
        let case = s.case.clone();
        let closed = drawn(&case, false);
        assert!(closed.iter().any(|t| t == "Adaptive mesh quality"), "{closed:?}");
        assert!(closed.iter().any(|t| t == "Base size") && closed.iter().any(|t| t == "More settings"), "{closed:?}");
        assert!(!closed.iter().any(|t| t == "Growth rate" || t == "Prism layer ratio"), "advanced rows are hidden: {closed:?}");
        assert!(closed.iter().any(|t| t.starts_with("Show 5 more")), "{closed:?}");
        let open = drawn(&case, true);
        assert!(open.iter().any(|t| t == "Growth rate") && open.iter().any(|t| t == "Prism layer ratio"), "{open:?}");
        // a value you set stays shown although the rest is hidden
        run(&mut s, "value.set", json!({"node": "meshes/Automated mesh", "field": "growth", "value": 1.3}));
        let closed = drawn(&s.case, false);
        assert!(closed.iter().any(|t| t == "Growth rate") && !closed.iter().any(|t| t == "Prism layer ratio"), "{closed:?}");
        run(&mut s, "value.set", json!({"node": "meshes/Automated mesh", "field": "mesher", "value": "tet"}));
        let tet = drawn(&s.case, true);
        assert!(tet.iter().any(|t| t == "Mesher") && !tet.iter().any(|t| t == "Adaptive mesh quality"), "{tet:?}");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn mesh_sizes_follow_parameters() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-studio-automesh-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let stl = dir.join("ball.stl");
        fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
        let mut s = fluidcraft_api::Session::default();
        let mut run = |id: &str, p: serde_json::Value| fluidcraft_api::execute(&mut s, id, p.clone()).unwrap_or_else(|e| panic!("{id} {p}: {}", e.message));
        run("geometry.import", json!({"path": stl, "unit": "m"}));
        run("case.set", json!({"speed": 10.0, "out": dir.join("out")}));
        run("solver.set", json!({"method": {"method": "fv_rans", "time": "steady", "turbulence": "k_omega_sst"}}));
        run("parameter.add", json!({"name": "h", "value": "0.5 m"}));
        run("value.bind", json!({"node": "meshes/Automated mesh", "field": "base_size", "expression": "${h}"}));
        let case = s.case.clone();
        let plan = Panel::default().plan("key", &case, "Automated mesh");
        assert!(plan.is_ok(), "{plan:?}");
        let fx = fx_of(&case, "Automated mesh");
        assert!(fx.is_bound("base_size") && fx.can_bind("controls.surface_size.metres") && fx.can_bind("controls.growth"));
        let ctx = egui::Context::default();
        let mut text = vec![];
        for _ in 0..2 {
            let (mut changes, mut binds) = (vec![], vec![]);
            let input = egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(700.0, 1500.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| {
                egui::Grid::new("sizes").num_columns(2).show(ui, |ui| value_rows(ui, "Automated mesh", &plan, &fx, &mut true, &mut changes, &mut binds));
            });
            assert!(changes.is_empty() && binds.is_empty(), "drawing asked for nothing");
            fn walk(s: &egui::Shape, out: &mut Vec<String>) {
                match s {
                    egui::Shape::Text(t) => out.push(t.galley.text().to_string()),
                    egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                    _ => {}
                }
            }
            text.clear();
            std::mem::take(&mut out.shapes).iter().for_each(|c| walk(&c.shape, &mut text));
            out.drop_without_applying_deltas();
        }
        assert!(!text.iter().any(|t| t.contains("widget ID")), "{text:?}");
        assert!(text.iter().any(|t| t == "${h}") && text.iter().any(|t| t == "= 0.5 m"), "{text:?}");
        assert!(text.iter().filter(|t| *t == "ƒx").count() >= 8, "a ƒx button on each of the other sizes: {text:?}");
        // the browser as it is when Studio starts shows the whole of every row
        let zones: Vec<MeshZone> = [
            ZoneShape::Sphere { centre: [-12.345, 6.789, 0.0], radius: 0.5 },
            ZoneShape::Box { min: [-12.345, 6.789, 0.0], max: [12.345, 9.0, 1.0] },
            ZoneShape::Cylinder { centre: [0.0; 3], axis: [1.0, 0.0, 0.0], radius: 0.5, length: 12.345 },
            ZoneShape::TurnedBox { centre: [-12.345, 6.789, 0.0], size: [12.345, 0.5, 1.25], turn: 337.5 },
        ]
        .into_iter()
        .enumerate()
        .map(|(k, shape)| MeshZone { name: format!("Refinement zone {k}"), shape, size: 0.0123 })
        .collect();
        let surfaces = plan.as_ref().map(|p| p.surfaces.clone()).unwrap_or_default();
        let controls: Vec<SurfaceControl> = [None, Some(MeshLength::Metres(0.0123)), Some(MeshLength::PercentOfBase(12.5))]
            .into_iter()
            .enumerate()
            .map(|(k, size)| SurfaceControl {
                name: format!("Surface control {k}"),
                surfaces: surfaces.iter().cloned().chain(["Ball with a long name/*".to_string()]).collect(),
                size,
                prism_layers: SurfaceLayers::Same,
            })
            .collect();
        let fits = |what: &str, draw: &mut dyn FnMut(&mut egui::Ui)| {
            let past = crate::app::past_the_edge(|ui| crate::app::grid(ui, &mut *draw));
            assert!(past.is_empty(), "{what}: cut off in a narrow panel: {past:#?}");
        };
        fits("the mesh", &mut |ui| {
            value_rows(ui, "Automated mesh", &plan, &fx, &mut true, &mut vec![], &mut vec![]);
            zones_row(ui, &zones, &plan);
            controls_row(ui, &controls);
        });
        for z in &zones {
            fits(&z.name, &mut |ui| zone_rows(ui, "Automated mesh", z, &plan, &mut vec![]));
        }
        for c in &controls {
            fits(&c.name, &mut |ui| control_rows(ui, "Automated mesh", c, &plan, &mut vec![]));
        }
        assert_eq!(binding_field("surface_size", true), "controls.surface_size.percent_of_base");
        assert_eq!(binding_field("y_plus", false), "controls.y_plus");
        std::fs::remove_dir_all(&dir).ok();
    }
}
