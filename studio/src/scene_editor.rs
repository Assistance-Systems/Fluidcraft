// SPDX-License-Identifier: AGPL-3.0-or-later
//! The field-scene editor in Studio's properties panel: the scene's view, outline and axes, its
//! displayers (added from ready-made starting points, shown or hidden, reordered, removed) and
//! the chosen displayer's shape and colours. The field pickers offer every field there is:
//! the solver's, the derived ones (vorticity, Q-criterion, ...) and the field functions, each
//! with its components (a vector's x, y, z and magnitude; a tensor's nine and its invariants).

use crate::app::field;
use crate::preflight::WARN;
use eframe::egui::{self, RichText};
use fluidcraft_case::scene::{
    Annotation, BarOrientation, ClipPlane, ColorBy, ColorScaleSpec, Colormap, Component, Displayer, FieldRef, Fill, FieldScene, Lighting, Mirror, MirrorAxis, NumberFormat, RangeSpec, Seeds,
    Shape, StreamDirection, VectorSites, View, MAX_CLIP_PLANES,
};
use fluidcraft_case::units::{self, ShownAs};
use fluidcraft_post::{FieldInfo, FieldKind, Origin};
use std::collections::HashMap;

/// How the editor's list of derived parts marks a physics zone, which a scene draws in the same way.
pub const ZONE: &str = "Physics zone";

/// What the editor needs to know about the case and its solution.
pub struct Context<'a> {
    /// Every field there is (or will be, before a run).
    pub catalog: &'a [FieldInfo],
    /// Boundary names a surfaces displayer can show.
    pub surfaces: &'a [String],
    /// The case's derived parts: name, shape label, and whether it is a surface (not a line or
    /// point); for a field scene also its physics zones ([`ZONE`]).
    pub parts: &'a [(String, &'static str, bool)],
    /// Middle of the part (or of the domain), m.
    pub centre: [f64; 3],
    /// Size of the part, m.
    pub size: f64,
    /// Inlet speed, m/s.
    pub speed: f64,
    /// The domain's box, from its smallest to its largest corner (once there is a solution), m.
    pub domain: Option<([f64; 3], [f64; 3])>,
    /// What the scene's colour bars span as it is drawn: their titles, the lowest and the highest
    /// value.
    pub ranges: &'a [(String, f64, f64)],
    /// The case's reports: name and display unit, for the Insert menu of an annotation's text.
    pub reports: &'a [(String, String)],
    /// The domain sides the setup makes symmetry boundaries: the axis, and whether it is the + side.
    pub symmetry: &'a [(MirrorAxis, bool)],
    /// With the fluid inside the parts, the surfaces it comes in through.
    pub inlets_inside: Option<&'a [String]>,
}

/// The scene's light: presets, then how much light every surface gets whichever way it faces
/// (ambient) and how strong the shine is (stored as `highlight`; on the screen "Highlight" is
/// what is selected, shown in the pick colour). The standard light is stored as none.
fn lighting_row(ui: &mut egui::Ui, lighting: &mut Option<Lighting>) {
    let mut l = lighting.unwrap_or_default();
    crate::app::in_row(ui, |ui| {
        for (name, preset, tip) in [
            ("Standard", Lighting::STANDARD, "shaded by how each face turns to the view, with a little shine"),
            ("Flat", Lighting::FLAT, "no shading: every surface shows its colour-bar colour exactly"),
            ("Strong", Lighting { ambient: 0.15, highlight: 0.4 }, "deep shading and a bright shine, to show the shape of a hull"),
        ] {
            if ui.selectable_label(l == preset, name).on_hover_text(tip).clicked() {
                l = preset;
            }
        }
        ui.add(egui::DragValue::new(&mut l.ambient).speed(0.01).range(0.0..=1.0).max_decimals(2).prefix("ambient "))
            .on_hover_text("share of its colour a surface shows whichever way it faces; 1 = no shading");
        let shine = fluidcraft_api::glossary::lookup("Shine").map(fluidcraft_api::glossary::tooltip).unwrap_or_default();
        ui.add(egui::DragValue::new(&mut l.highlight).speed(0.01).range(0.0..=1.0).max_decimals(2).prefix("shine ")).on_hover_text(shine);
    });
    let l = l.clamped();
    *lighting = (l != Lighting::STANDARD).then_some(l);
}

/// Which displayer is being edited, per scene.
#[derive(Default)]
pub struct SceneEditor {
    selected: HashMap<String, usize>,
}

impl SceneEditor {
    /// Choose displayer `i` of scene `name` to edit, as after Show in scene added it.
    pub fn choose(&mut self, name: &str, i: usize) {
        self.selected.insert(name.to_string(), i);
    }

    /// Edit field scene `name`. Changes go straight into `f`; Studio makes the undo point.
    pub fn ui(&mut self, ui: &mut egui::Ui, name: &str, f: &mut FieldScene, cx: &Context, current: Option<View>) {
        // a width at all is what makes a note wrap at the edge of the panel
        let wide = ui.clip_rect().width();
        egui::Grid::new("field_scene").num_columns(2).max_col_width(wide).striped(true).spacing([12.0, 6.0]).show(ui, |ui| {
            // (in line with the list, not halfway down the rows of a camera of its own)
            crate::app::in_row(ui, |ui| field(ui, "View"));
            view_picker(ui, &mut f.view, current, cx);
            ui.end_row();
            field(ui, "Show");
            crate::app::in_row(ui, |ui| {
                ui.checkbox(&mut f.outline, "Outline").on_hover_text("the edges of the domain");
                ui.checkbox(&mut f.axes, "Axes").on_hover_text("X, Y, Z in the corner");
            });
            ui.end_row();
            field(ui, "Background").on_hover_text("The view's colour behind the scene; pictures saved from it get it too");
            crate::app::in_row(ui, |ui| {
                let mut own = f.background.is_some();
                if ui.checkbox(&mut own, "own colour").on_hover_text("off = the window's colour").changed() {
                    f.background = own.then_some([1.0, 1.0, 1.0]);
                }
                if let Some(c) = &mut f.background {
                    colour_button(ui, c);
                    for (name, rgb) in [("white", [1.0, 1.0, 1.0]), ("black", [0.0, 0.0, 0.0]), ("grey", [0.32, 0.34, 0.38])] {
                        if ui.small_button(name).clicked() {
                            *c = rgb;
                        }
                    }
                }
            });
            ui.end_row();
            field(ui, "Lighting").on_hover_text("The scene's light, a headlight along the view direction (STAR-CCM+: scene lights)");
            lighting_row(ui, &mut f.lighting);
            ui.end_row();
            annotations_row(ui, f, cx);
            clip_row(ui, f, cx);
            mirror_row(ui, f, cx);
        });

        ui.add_space(6.0);
        let sel_now = self.selected.entry(name.to_string()).or_insert(0);
        parts_ui(ui, f, cx, sel_now);
        ui.add_space(6.0);
        crate::app::in_row(ui, |ui| {
            ui.label(RichText::new("Displayers").strong());
            ui.menu_button("Add…", |ui| {
                for (label, make) in presets(cx) {
                    if ui.button(label).clicked() {
                        // the edit scene.add_displayer makes (Show in scene)
                        let i = f.add_displayer(make());
                        self.selected.insert(name.to_string(), i);
                        ui.close();
                    }
                }
            });
        });
        let sel = self.selected.entry(name.to_string()).or_insert(0);
        if f.displayers.is_empty() {
            ui.weak("Nothing to draw yet: Add… a section plane, the part's surfaces, streamlines, an isosurface, arrows or a threshold.");
            return;
        }
        *sel = (*sel).min(f.displayers.len() - 1);
        let mut action = None;
        for (i, d) in f.displayers.iter_mut().enumerate() {
            crate::app::in_row(ui, |ui| {
                ui.checkbox(&mut d.visible, "").on_hover_text("show or hide");
                if ui.selectable_label(*sel == i, &d.name).clicked() {
                    *sel = i;
                }
                ui.weak(d.shape.label());
            });
            let _ = &mut action;
        }
        crate::app::in_row(ui, |ui| {
            if ui.small_button("Up").on_hover_text("draw it earlier (under the others)").clicked() && *sel > 0 {
                action = Some(Move::Up);
            }
            if ui.small_button("Down").on_hover_text("draw it later (over the others)").clicked() && *sel + 1 < f.displayers.len() {
                action = Some(Move::Down);
            }
            if ui.small_button("Copy").clicked() {
                action = Some(Move::Copy);
            }
            if ui.small_button("Remove").clicked() {
                action = Some(Move::Remove);
            }
        });
        match action {
            Some(Move::Up) => {
                f.displayers.swap(*sel, *sel - 1);
                *sel -= 1;
            }
            Some(Move::Down) => {
                f.displayers.swap(*sel, *sel + 1);
                *sel += 1;
            }
            Some(Move::Copy) => {
                let mut d = f.displayers[*sel].clone();
                d.name = unique(&f.displayers, &d.name);
                f.displayers.insert(*sel + 1, d);
                *sel += 1;
            }
            Some(Move::Remove) => {
                f.displayers.remove(*sel);
                *sel = sel.saturating_sub(1);
            }
            None => {}
        }
        if f.displayers.is_empty() {
            return;
        }
        let i = *sel;
        ui.separator();
        ui.push_id(("displayer", i), |ui| displayer_ui(ui, &mut f.displayers[i], cx));
    }
}

/// The scene's parts as one list (STAR-CCM+: the scene's Parts): every wall, every derived
/// surface and every physics zone with a tick for whether the scene draws it. Ticking a part gives it a displayer of its
/// own, coloured like the scene's first, so each part can have its own colour, opacity and
/// edges; clicking a part's name opens that displayer's properties below.
fn parts_ui(ui: &mut egui::Ui, f: &mut FieldScene, cx: &Context, sel: &mut usize) {
    let mut names: Vec<(String, bool)> = cx.surfaces.iter().map(|s| (s.clone(), false)).collect();
    names.extend(cx.parts.iter().filter(|p| p.2).map(|p| (p.0.clone(), true)));
    if names.is_empty() {
        return;
    }
    // the displayer that draws `n` as a surface, and whether it draws every wall
    let find = |f: &FieldScene, n: &str, derived: bool| {
        f.displayers.iter().position(|d| matches!(&d.shape, Shape::Surfaces { names } if names.iter().any(|x| x == n) || (names.is_empty() && !derived)))
    };
    ui.label(RichText::new("Parts").strong()).on_hover_text("Tick the walls, derived parts and physics zones this scene draws. Each ticked part has a displayer of its own: click its name to give it its own colour, opacity or cell edges.");
    let mut change: Option<(String, bool, bool)> = None;
    egui::ScrollArea::vertical().id_salt("scene_parts").max_height(180.0).show(ui, |ui| {
        for (n, derived) in &names {
            let at = find(f, n, *derived);
            let mut on = at.is_some_and(|i| f.displayers[i].visible);
            crate::app::in_row(ui, |ui| {
                if ui.checkbox(&mut on, "").changed() {
                    change = Some((n.clone(), *derived, on));
                }
                let zone = cx.parts.iter().any(|p| p.0 == *n && p.1 == ZONE);
                let text = match derived {
                    true if zone => format!("{n}  (physics zone)"),
                    true => format!("{n}  (derived part)"),
                    false => n.clone(),
                };
                match at {
                    Some(i) => {
                        if ui.selectable_label(*sel == i, text).on_hover_text("open this part's displayer in the editor").clicked() {
                            *sel = i;
                        }
                    }
                    None => {
                        ui.weak(text);
                    }
                }
            });
        }
    });
    if let Some((n, derived, on)) = change {
        set_part(f, cx, &n, derived, on, sel);
    }
}

/// Tick (`on`) or untick part `n` in the scene; `sel` follows to the displayer made or shown.
fn set_part(f: &mut FieldScene, cx: &Context, n: &str, derived: bool, on: bool, sel: &mut usize) {
    let n = n.to_string();
    let find = |f: &FieldScene, n: &str, derived: bool| {
        f.displayers.iter().position(|d| matches!(&d.shape, Shape::Surfaces { names } if names.iter().any(|x| x == n) || (names.is_empty() && !derived)))
    };
    if on {
        match find(f, &n, derived) {
            // a hidden displayer of it: show it again
            Some(i) => {
                f.displayers[i].visible = true;
                *sel = i;
            }
            None => {
                let color = f.displayers.iter().find(|d| matches!(d.color, ColorBy::Field { .. })).map(|d| d.color.clone()).unwrap_or_else(|| colored("Pressure", Component::Magnitude, Colormap::CoolWarm));
                // a zone is a closed shape: see-through, so it hides nothing
                let zone = cx.parts.iter().any(|p| p.0 == n && p.1 == ZONE);
                let mut d = Displayer::new(unique(&f.displayers, &n), Shape::Surfaces { names: vec![n] }, color);
                d.opacity = if zone { 0.6 } else { 1.0 };
                f.displayers.push(d);
                *sel = f.displayers.len() - 1;
            }
        }
    } else if let Some(i) = find(f, &n, derived) {
        let Shape::Surfaces { names: on_names } = &mut f.displayers[i].shape else { return };
        if on_names.is_empty() {
            // "every wall": all the others, by name
            *on_names = cx.surfaces.iter().filter(|s| **s != n).cloned().collect();
            if on_names.is_empty() {
                f.displayers.remove(i);
            }
        } else if on_names.len() == 1 {
            f.displayers.remove(i);
        } else {
            on_names.retain(|x| *x != n);
        }
        *sel = (*sel).min(f.displayers.len().saturating_sub(1));
    }
}

/// The text of an annotation the Insert menu adds: what it writes when the picture is drawn.
fn insert_menu(ui: &mut egui::Ui, text: &mut String, cx: &Context) {
    ui.menu_button("Insert", |ui| {
        let mut put = |ui: &mut egui::Ui, label: &str, what: String, tip: &str| {
            if ui.button(label).on_hover_text(tip).clicked() {
                if !text.is_empty() && !text.ends_with(' ') {
                    text.push(' ');
                }
                text.push_str(&what);
                ui.close();
            }
        };
        put(ui, "Time", "{time}".into(), "the time of the fields shown, as 0.250 s");
        put(ui, "Step", "{step}".into(), "the time step or iteration of the fields shown");
        put(ui, "Run", "{run}".into(), "the run the fields come from, such as run 3");
        put(ui, "Case", "{case}".into(), "the case's name");
        ui.menu_button("Report value", |ui| {
            if cx.reports.is_empty() {
                ui.weak("the case has no reports");
            }
            for (name, unit) in cx.reports {
                let tip = format!("the value of the report {name} at the fields shown, with its unit{}; add :.3 for 3 decimals", if unit.is_empty() { String::new() } else { format!(" ({unit})") });
                put(ui, name, format!("{{report:{name}}}"), &tip);
            }
        });
    })
    .response
    .on_hover_text(fluidcraft_api::glossary::lookup("Live value").map(fluidcraft_api::glossary::tooltip).unwrap_or_default());
}

/// A scene's texts: the ready-made time and step, and any lines of text with live values.
fn annotations_row(ui: &mut egui::Ui, f: &mut FieldScene, cx: &Context) {
    field(ui, "Annotation").on_hover_text(
        "Lines of text on the picture (STAR-CCM+: text annotations). Place each by its width fraction and height fraction, 0 to 1 from the picture's first pixel. Placeholders such as {time}, {step} and {report:Drag force} are filled in each time the picture is drawn.",
    );
    ui.vertical(|ui| {
        let mut on = f.shows_time_and_step();
        if ui.checkbox(&mut on, "Show time and step").on_hover_text("A line of text with the time and step of the fields shown, centred along the picture's first rows (height fraction 0.05); it follows the run").changed() {
            f.show_time_and_step(on);
        }
        let mut gone = None;
        for (i, a) in f.annotations.iter_mut().enumerate() {
            crate::app::in_row(ui, |ui| {
                ui.add(egui::TextEdit::singleline(&mut a.text).desired_width(170.0).hint_text("text, or Insert a live value"));
                insert_menu(ui, &mut a.text, cx);
                ui.add(egui::DragValue::new(&mut a.x).speed(0.005).range(0.0..=1.0).max_decimals(2).prefix("Width fraction "))
                    .on_hover_text("where the middle of the text is along the picture's width: 0 at the first pixel of a row, 1 at its end");
                ui.add(egui::DragValue::new(&mut a.y).speed(0.005).range(0.0..=1.0).max_decimals(2).prefix("Height fraction "))
                    .on_hover_text("where the middle of the text is along the picture's height: 0 at the first row, 1 at the last");
                ui.add(egui::DragValue::new(&mut a.size).speed(0.2).range(6.0..=96.0).max_decimals(0).suffix(" pt"));
                if ui.small_button("×").on_hover_text("remove this text").clicked() {
                    gone = Some(i);
                }
            });
        }
        if let Some(i) = gone {
            f.annotations.remove(i);
        }
        if ui.button("Add text").clicked() {
            let y = 0.05 + 0.06 * f.annotations.len() as f32;
            f.annotations.push(Annotation { y: y.min(0.95), ..Annotation::new("") });
        }
    });
    ui.end_row();
}

/// "X", "Y" or "Z" of axis `a`.
fn axis_name(a: usize) -> &'static str {
    ["X", "Y", "Z"][a % 3]
}

/// Where a clip plane across `axis` starts: the middle of the domain, else of the part.
fn clip_start(cx: &Context, axis: usize) -> f64 {
    cx.domain.map_or(cx.centre[axis], |(lo, hi)| 0.5 * (lo[axis] + hi[axis]))
}

/// The scene's clip planes: each hides one side of a plane, in every clipped displayer.
fn clip_row(ui: &mut egui::Ui, f: &mut FieldScene, cx: &Context) {
    field(ui, "Clip planes").on_hover_text("Planes that hide what lies on one side of them, to look inside (STAR-CCM+: clip planes). \"Hide X > 0\" removes what has X above 0. Every displayer is clipped unless its Clipped box is off.");
    ui.vertical(|ui| {
        let mut gone = None;
        for (i, c) in f.clip.iter_mut().enumerate() {
            crate::app::in_row(ui, |ui| {
                ui.checkbox(&mut c.enabled, "").on_hover_text("Enabled: off keeps the plane but hides nothing");
                match c.axis_aligned() {
                    Some((a, hide_positive)) => {
                        ui.label(format!("Hide {} {}", axis_name(a), if hide_positive { ">" } else { "<" }));
                        let step = 0.01 * cx.size.max(1e-6);
                        let mut at = c.point[a];
                        if ui.add(crate::xyz::dragged(&mut at, "m", step)).on_hover_text(format!("where the plane cuts the {} axis", axis_name(a))).changed() {
                            c.point = [0.0; 3];
                            c.point[a] = at;
                        }
                        if ui.small_button("Other side").on_hover_text("hide what is on the other side of the plane").clicked() {
                            c.normal = [0.0; 3];
                            c.normal[a] = if hide_positive { -1.0 } else { 1.0 };
                        }
                    }
                    None => {
                        ui.label(c.label());
                        ui.add_enabled_ui(true, |ui| crate::xyz::point(ui, &mut c.point, 0.01 * cx.size.max(1e-6)));
                    }
                }
                if ui.small_button("×").on_hover_text("remove this clip plane").clicked() {
                    gone = Some(i);
                }
            });
        }
        if let Some(i) = gone {
            f.clip.remove(i);
        }
        crate::app::in_row(ui, |ui| {
            let room = f.clip.len() < MAX_CLIP_PLANES;
            ui.add_enabled_ui(room, |ui| {
                ui.menu_button("Add clip plane", |ui| {
                    for a in 0..3 {
                        let at = clip_start(cx, a);
                        ui.menu_button(axis_name(a), |ui| {
                            for hide_positive in [true, false] {
                                let c = ClipPlane::across(a, at, hide_positive);
                                if ui.button(c.label()).clicked() {
                                    f.clip.push(c);
                                    ui.close();
                                }
                            }
                        });
                    }
                })
                .response
                .on_hover_text("Across X, Y or Z at the middle of the domain, hiding one side; drag its position afterwards")
                .on_disabled_hover_text("a scene has at most six clip planes");
            });
            if !f.clip.is_empty() && ui.button("Reset").on_hover_text("remove every clip plane").clicked() {
                f.clip.clear();
            }
        });
    });
    ui.end_row();
}

/// Mirror at the setup's symmetry boundaries, for a half model.
fn mirror_row(ui: &mut egui::Ui, f: &mut FieldScene, cx: &Context) {
    field(ui, "Mirror").on_hover_text("Draw reflected copies so that a half model shows whole (STAR-CCM+: symmetry transform). Per displayer: choose its Mirror below.");
    crate::app::in_row(ui, |ui| {
        let has = !cx.symmetry.is_empty();
        let names: Vec<String> = cx.symmetry.iter().map(|(a, pos)| format!("{}{}", a.name(), if *pos { "+" } else { "-" })).collect();
        let tip = if has { format!("Mirror every displayer at the domain sides that are symmetry boundaries ({})", names.join(", ")) } else { "The setup has no symmetry boundary on a side of the domain".to_string() };
        ui.add_enabled(has, egui::Checkbox::new(&mut f.mirror_at_symmetry, "Mirror at symmetry boundaries")).on_hover_text(tip.clone()).on_disabled_hover_text(tip);
    });
    ui.end_row();
}

/// The mirror plane of a domain side: the axis and where the side lies (0 before there is a solution).
fn symmetry_plane(cx: &Context, axis: MirrorAxis, positive: bool) -> Mirror {
    let at = cx.domain.map_or(0.0, |(lo, hi)| if positive { hi[axis.index()] } else { lo[axis.index()] });
    Mirror { normal: axis, at }
}

/// A displayer's own mirror: none, a quick one for each symmetry boundary side, or a plane of
/// your own.
fn displayer_mirror_row(ui: &mut egui::Ui, d: &mut Displayer, cx: &Context) {
    field(ui, "Mirror");
    crate::app::in_row(ui, |ui| {
        let label = d.mirror.map_or("None".to_string(), |m| m.label());
        egui::ComboBox::from_id_salt("displayer_mirror").selected_text(label).show_ui(ui, |ui| {
            if ui.selectable_label(d.mirror.is_none(), "None").clicked() {
                d.mirror = None;
            }
            for (axis, positive) in cx.symmetry {
                let m = symmetry_plane(cx, *axis, *positive);
                if ui.selectable_label(d.mirror == Some(m), format!("{} (symmetry boundary)", m.label())).clicked() {
                    d.mirror = Some(m);
                }
            }
            for axis in [MirrorAxis::X, MirrorAxis::Y, MirrorAxis::Z] {
                let m = Mirror { normal: axis, at: d.mirror.filter(|m| m.normal == axis).map_or(0.0, |m| m.at) };
                if ui.selectable_label(d.mirror.is_some_and(|c| c.normal == axis), m.label()).clicked() {
                    d.mirror = Some(m);
                }
            }
        });
        if let Some(m) = &mut d.mirror {
            ui.add(crate::xyz::dragged(&mut m.at, "m", 0.01 * cx.size.max(1e-6))).on_hover_text("where the mirror plane cuts its axis");
        }
    });
    ui.end_row();
}

enum Move {
    Up,
    Down,
    Copy,
    Remove,
}

/// `base`, or `base 2`, `base 3`, ... so displayer names stay apart.
fn unique(ds: &[Displayer], base: &str) -> String {
    Displayer::unique_name(ds, base)
}

fn has(cx: &Context, name: &str) -> bool {
    cx.catalog.iter().any(|i| i.name == name && i.error.is_none())
}

fn colored(name: &str, component: Component, map: Colormap) -> ColorBy {
    ColorBy::Field { field: FieldRef::component(name, component), scale: ColorScaleSpec { map, ..Default::default() } }
}

/// The preset with streamlines, by where they start ([`stream_seeds`]).
const STREAMLINES: &str = "Streamlines from a seed line on the −X side of the part";
const STREAMLINES_INSIDE: &str = "Streamlines from the inlets";

/// Where streamlines start: on a line across the flow on the −X side of the part, or spread over the
/// inlets when the fluid is inside the parts.
fn stream_seeds(cx: &Context) -> Seeds {
    let (c, l) = (cx.centre, cx.size.max(1e-6));
    match cx.inlets_inside {
        None => {
            let x = c[0] - 0.75 * l;
            Seeds::Line { from: [x, c[1] - 0.75 * l, c[2]], to: [x, c[1] + 0.75 * l, c[2]], count: 20 }
        }
        // a closed tank
        Some([]) => Seeds::Sphere { centre: c, radius: 0.35 * l, count: 50 },
        Some(inlets) => Seeds::Surfaces { names: inlets.to_vec(), count: 50 },
    }
}

type Preset<'a> = (&'static str, Box<dyn Fn() -> Displayer + 'a>);

/// Ready-made displayers, placed around the part: what most scenes start from.
fn presets<'a>(cx: &'a Context) -> Vec<Preset<'a>> {
    let c = cx.centre;
    let l = cx.size.max(1e-6);
    let speed = cx.speed.max(1e-9);
    let pressure = if has(cx, "Pressure coefficient") { "Pressure coefficient" } else { "Pressure" };
    let mut v: Vec<Preset> = vec![
        (
            "Section plane coloured by velocity",
            Box::new(move || {
                Displayer::new("Velocity on a plane", Shape::Section { origin: c, normal: [0.0, 0.0, 1.0] }, colored("Velocity", Component::Magnitude, Colormap::BlueRed))
            }),
        ),
        (
            "Part surfaces coloured by pressure",
            Box::new(move || Displayer::new("Pressure on the part", Shape::Surfaces { names: vec![] }, colored(pressure, Component::Magnitude, Colormap::CoolWarm))),
        ),
        (
            if cx.inlets_inside.is_some() { STREAMLINES_INSIDE } else { STREAMLINES },
            Box::new(move || {
                let shape = Shape::Streamlines {
                    field: "Velocity".into(),
                    seeds: stream_seeds(cx),
                    direction: StreamDirection::Both,
                    max_length: 0.0,
                    step: 0.0,
                    max_steps: 0,
                };
                Displayer::new("Streamlines", shape, colored("Velocity", Component::Magnitude, Colormap::BlueRed))
            }),
        ),
        (
            "Constrained streamlines on the part (oil film)",
            Box::new(move || {
                let shape = Shape::SurfaceStreamlines { field: "Velocity".into(), on: vec![], count: 300, direction: StreamDirection::Both, max_length: 0.0 };
                Displayer::new("Near-wall flow", shape, colored("Velocity", Component::Magnitude, Colormap::BlueRed))
            }),
        ),
        (
            "Vortices (Q-criterion isosurface)",
            Box::new(move || {
                // Q is (speed / length)² in size where the flow turns; a quarter of that shows the main vortices
                let q = 0.25 * (speed / l).powi(2);
                Displayer::new("Vortices", Shape::Isosurface { field: FieldRef::new("Q-criterion"), value: q }, colored("Velocity", Component::Magnitude, Colormap::BlueRed))
            }),
        ),
        (
            "Velocity arrows on a plane",
            Box::new(move || {
                let shape = Shape::Vectors {
                    field: "Velocity".into(),
                    at: VectorSites::Section { origin: c, normal: [0.0, 0.0, 1.0] },
                    scale: 0.0,
                    spacing: 0.0,
                    solid: false,
                    projected: false,
                    uniform: false,
                };
                Displayer::new("Velocity arrows", shape, colored("Velocity", Component::Magnitude, Colormap::Viridis))
            }),
        ),
        (
            "Reversed flow (Velocity X below 0)",
            Box::new(move || {
                let shape = Shape::Threshold { field: FieldRef::component("Velocity", Component::X), min: -10.0 * speed, max: 0.0 };
                let mut d = Displayer::new("Reversed flow", shape, ColorBy::Solid { rgb: [0.2, 0.45, 0.9] });
                d.opacity = 0.6;
                d
            }),
        ),
    ];
    v.push((
        "3D model from a file (display only)",
        Box::new(|| Displayer::new("3D model", Shape::Model { path: Default::default(), placement: Default::default() }, ColorBy::default())),
    ));
    if has(cx, "Residence time") {
        v.push((
            "Particle tracks coloured by residence time",
            Box::new(move || {
                let shape = Shape::ParticleTracks { injectors: vec![], tracks: true, parcels: true };
                Displayer::new("Particle tracks", shape, colored("Residence time", Component::Magnitude, Colormap::Viridis))
            }),
        ));
    }
    if has(cx, "Mixing plane band") {
        v.push((
            "Mixing plane bands (the cells along each plane)",
            Box::new(move || {
                // the bands are counted from 1; the other cells have none
                let shape = Shape::Threshold { field: FieldRef::new("Mixing plane band"), min: 0.5, max: 1.0e4 };
                Displayer::new("Mixing plane bands", shape, colored("Mixing plane band", Component::Magnitude, Colormap::Viridis))
            }),
        ));
    }
    if has(cx, "Water fraction") {
        v.push((
            "Free surface (water fraction 0.5)",
            Box::new(move || {
                let mut d = Displayer::new("Free surface", Shape::Isosurface { field: FieldRef::new("Water fraction"), value: 0.5 }, ColorBy::Solid { rgb: [0.3, 0.55, 0.85] });
                d.opacity = 0.8;
                d
            }),
        ));
    }
    // a gas that compresses (the density-based solver): the Mach number, and the numerical
    // schlieren (|∇ρ|) in grey, where shocks and expansion fans show as bright lines
    if has(cx, "Mach number") {
        v.push((
            "Section plane coloured by Mach number",
            Box::new(move || Displayer::new("Mach number on a plane", Shape::Section { origin: c, normal: [0.0, 0.0, 1.0] }, colored("Mach number", Component::Magnitude, Colormap::BlueRed))),
        ));
    }
    if has(cx, "Schlieren") {
        v.push((
            "Section plane coloured by the density gradient (schlieren)",
            Box::new(move || Displayer::new("Schlieren on a plane", Shape::Section { origin: c, normal: [0.0, 0.0, 1.0] }, colored("Schlieren", Component::Magnitude, Colormap::Grayscale))),
        ));
    }
    // melting and solidification: the melt front, and the liquid fraction on a plane
    if has(cx, "Liquid fraction") {
        v.push((
            "Melt front (liquid fraction 0.5)",
            Box::new(move || Displayer::new("Melt front", Shape::Isosurface { field: FieldRef::new("Liquid fraction"), value: 0.5 }, ColorBy::Solid { rgb: [0.9, 0.5, 0.2] })),
        ));
        v.push((
            "Section plane coloured by liquid fraction",
            Box::new(move || {
                Displayer::new("Liquid fraction on a plane", Shape::Section { origin: c, normal: [0.0, 0.0, 1.0] }, colored("Liquid fraction", Component::Magnitude, Colormap::CoolWarm))
            }),
        ));
    }
    // ventilation and comfort: a level section at the head height of seated people, 1.1 m above
    // the floor (ISO 7726), once the domain is known and taller than that; else through the middle
    let head = match cx.domain {
        Some((lo, hi)) if hi[2] - lo[2] > 1.1 => [c[0], c[1], lo[2] + 1.1],
        _ => c,
    };
    for (field, label, name, map, range) in VENTILATION_SECTIONS {
        if has(cx, field) {
            v.push((
                label,
                Box::new(move || {
                    let mut color = colored(field, Component::Magnitude, map.clone());
                    if let (ColorBy::Field { scale, .. }, Some((min, max))) = (&mut color, range) {
                        scale.range = RangeSpec::Fixed { min, max };
                    }
                    Displayer::new(name, Shape::Section { origin: head, normal: [0.0, 0.0, 1.0] }, color)
                }),
            ));
        }
    }
    v.push((
            "Mesh (cell edges) on the part",
            Box::new(move || {
                let mut d = Displayer::new("Mesh", Shape::Surfaces { names: vec![] }, ColorBy::Solid { rgb: [0.8; 3] });
                d.edges = true;
                d
            }),));
    v
}

/// The ventilation and comfort sections the presets offer: field, preset, displayer name,
/// colours and a fixed colour range (PMV from −2 to +2, where ISO 7730 recommends it, around
/// neutral; none: the solution's).
type VentilationSection = (&'static str, &'static str, &'static str, Colormap, Option<(f64, f64)>);
const VENTILATION_SECTIONS: [VentilationSection; 5] = [
    ("Age of air", "Section at seated head height coloured by the age of air", "Age of air", Colormap::Viridis, None),
    ("PMV", "Section at seated head height coloured by PMV", "PMV", Colormap::CoolWarm, Some((-2.0, 2.0))),
    ("PPD", "Section at seated head height coloured by PPD", "PPD", Colormap::Viridis, None),
    ("Draught rate", "Section at seated head height coloured by the draught rate", "Draught rate", Colormap::Viridis, None),
    ("Relative humidity", "Section at seated head height coloured by relative humidity", "Relative humidity", Colormap::BlueRed, None),
];

/// The field scenes "New scene" offers, as STAR-CCM+ offers scalar, vector and streamline
/// scenes: one ready-made displayer placed around the part, with the part drawn in grey beside
/// it (unless the part itself is what is coloured).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Starter {
    /// STAR-CCM+'s scalar, vector and streamline scenes: one displayer on a derived part (else
    /// the walls), the part and the field picked in its panel.
    ScalarScene,
    MeshScene,
    VectorScene,
    StreamlineScene,
    Scalar,
    Pressure,
    Vector,
    Streamlines,
    SurfaceStreamlines,
    Vortices,
    FreeSurface,
    /// A gas that compresses: a section coloured by the Mach number, and the numerical schlieren.
    Mach,
    Schlieren,
    /// Ventilation and comfort: a section at seated head height coloured by one of their fields.
    AgeOfAir,
    Pmv,
    Ppd,
    DraughtRate,
    Humidity,
    Empty,
}

impl Starter {
    pub const ALL: [Starter; 19] = [
        Starter::ScalarScene,
        Starter::MeshScene,
        Starter::VectorScene,
        Starter::StreamlineScene,
        Starter::Scalar,
        Starter::Pressure,
        Starter::Vector,
        Starter::Streamlines,
        Starter::SurfaceStreamlines,
        Starter::Vortices,
        Starter::FreeSurface,
        Starter::Mach,
        Starter::Schlieren,
        Starter::AgeOfAir,
        Starter::Pmv,
        Starter::Ppd,
        Starter::DraughtRate,
        Starter::Humidity,
        Starter::Empty,
    ];

    /// The menu entry.
    pub fn label(self) -> &'static str {
        match self {
            Starter::ScalarScene => "Scalar scene",
            Starter::MeshScene => "Mesh scene",
            Starter::VectorScene => "Vector scene",
            Starter::StreamlineScene => "Streamline scene",
            Starter::Scalar => "Scalar: section coloured by velocity",
            Starter::Pressure => "Scalar: part coloured by pressure",
            Starter::Vector => "Vector: velocity arrows on a section",
            Starter::Streamlines => "Streamlines from a seed line or the inlets",
            Starter::SurfaceStreamlines => "Constrained streamlines on the part (oil film)",
            Starter::Vortices => "Vortices (Q-criterion isosurface)",
            Starter::FreeSurface => "Free surface (water fraction 0.5)",
            Starter::Mach => "Scalar: section coloured by Mach number",
            Starter::Schlieren => "Schlieren: section coloured by the density gradient",
            Starter::AgeOfAir => "Ventilation: age of air at seated head height",
            Starter::Pmv => "Comfort: PMV at seated head height",
            Starter::Ppd => "Comfort: PPD at seated head height",
            Starter::DraughtRate => "Comfort: draught rate at seated head height",
            Starter::Humidity => "Humidity: relative humidity at seated head height",
            Starter::Empty => "Empty: add displayers yourself",
        }
    }

    /// The new scene's name (made unique by the case).
    pub fn scene_name(self) -> &'static str {
        match self {
            Starter::ScalarScene => "Scalar scene",
            Starter::MeshScene => "Mesh scene",
            Starter::VectorScene => "Vector scene",
            Starter::StreamlineScene => "Streamline scene",
            Starter::Scalar => "Velocity section",
            Starter::Pressure => "Pressure on the part",
            Starter::Vector => "Velocity vectors",
            Starter::Streamlines => "Streamlines",
            Starter::SurfaceStreamlines => "Near-wall flow",
            Starter::Vortices => "Vortices",
            Starter::FreeSurface => "Free surface",
            Starter::Mach => "Mach number",
            Starter::Schlieren => "Schlieren",
            Starter::AgeOfAir => "Age of air",
            Starter::Pmv => "PMV",
            Starter::Ppd => "PPD",
            Starter::DraughtRate => "Draught rate",
            Starter::Humidity => "Relative humidity",
            Starter::Empty => "Field scene",
        }
    }

    /// The preset it starts from (see [`presets`]), with the fluid `inside` the parts or around them.
    fn preset(self, inside: bool) -> Option<&'static str> {
        match self {
            Starter::Scalar => Some("Section plane coloured by velocity"),
            Starter::Pressure => Some("Part surfaces coloured by pressure"),
            Starter::Vector => Some("Velocity arrows on a plane"),
            Starter::Streamlines => Some(if inside { STREAMLINES_INSIDE } else { STREAMLINES }),
            Starter::SurfaceStreamlines => Some("Constrained streamlines on the part (oil film)"),
            Starter::Vortices => Some("Vortices (Q-criterion isosurface)"),
            Starter::FreeSurface => Some("Free surface (water fraction 0.5)"),
            Starter::Mach => Some("Section plane coloured by Mach number"),
            Starter::Schlieren => Some("Section plane coloured by the density gradient (schlieren)"),
            Starter::AgeOfAir | Starter::Pmv | Starter::Ppd | Starter::DraughtRate | Starter::Humidity => self.ventilation().map(|v| v.1),
            Starter::Empty | Starter::ScalarScene | Starter::MeshScene | Starter::VectorScene | Starter::StreamlineScene => None,
        }
    }

    /// True for the three STAR-style scenes.
    pub fn is_generic(self) -> bool {
        matches!(self, Starter::ScalarScene | Starter::MeshScene | Starter::VectorScene | Starter::StreamlineScene)
    }

    /// The ventilation section it shows, for the ventilation and comfort starters.
    fn ventilation(self) -> Option<&'static VentilationSection> {
        let field = match self {
            Starter::AgeOfAir => "Age of air",
            Starter::Pmv => "PMV",
            Starter::Ppd => "PPD",
            Starter::DraughtRate => "Draught rate",
            Starter::Humidity => "Relative humidity",
            _ => return None,
        };
        VENTILATION_SECTIONS.iter().find(|v| v.0 == field)
    }

    /// Whether the case has what it shows: the free surface needs water, the Mach number and
    /// the schlieren a gas that compresses, the ventilation and comfort sections their field.
    pub fn offered(self, fields: &[&str]) -> bool {
        match (self.ventilation(), self) {
            (Some(v), _) => fields.contains(&v.0),
            (None, Starter::FreeSurface) => fields.contains(&"Water fraction"),
            (None, Starter::Mach) => fields.contains(&"Mach number"),
            (None, Starter::Schlieren) => fields.contains(&"Schlieren"),
            (None, _) => true,
        }
    }
}

/// A new field scene from `starter`, its displayers placed around the part.
pub fn new_scene(cx: &Context, starter: Starter) -> FieldScene {
    let mut f = FieldScene::default();
    // the time and step of the fields shown, as every new field scene has them
    f.show_time_and_step(true);
    if starter.is_generic() {
        // on the first derived surface (a plane, grid, isosurface, sphere…), else on the walls
        let part: Vec<String> = cx.parts.iter().find(|p| p.2).map(|p| vec![p.0.clone()]).unwrap_or_default();
        let speed = colored("Velocity", Component::Magnitude, Colormap::BlueRed);
        let d = match starter {
            Starter::ScalarScene => {
                let pressure = if has(cx, "Pressure coefficient") { "Pressure coefficient" } else { "Pressure" };
                let color = if part.is_empty() { colored(pressure, Component::Magnitude, Colormap::CoolWarm) } else { speed };
                Displayer::new("Scalar", Shape::Surfaces { names: part.clone() }, color)
            }
            Starter::MeshScene => {
                // the cell edges on the part (or the first derived part), no colours
                let mut d = Displayer::new("Mesh", Shape::Surfaces { names: part.clone() }, ColorBy::Solid { rgb: [0.8; 3] });
                d.edges = true;
                d
            }
            Starter::VectorScene => {
                let shape = Shape::Vectors { field: "Velocity".into(), at: VectorSites::Surfaces { names: part.clone() }, scale: 0.0, spacing: 0.0, solid: false, projected: false, uniform: false };
                Displayer::new("Vector", shape, colored("Velocity", Component::Magnitude, Colormap::Viridis))
            }
            _ => {
                let seeds = if part.is_empty() { stream_seeds(cx) } else { Seeds::Surfaces { names: part.clone(), count: 50 } };
                let shape = Shape::Streamlines { field: "Velocity".into(), seeds, direction: StreamDirection::Both, max_length: 0.0, step: 0.0, max_steps: 0 };
                Displayer::new("Streamlines", shape, speed)
            }
        };
        // the part in grey beside it, unless the displayer is on the part
        if !matches!(&d.shape, Shape::Surfaces { names } if names.is_empty()) {
            f.displayers.push(fluidcraft_api::scenes::grey_part(cx.inlets_inside.is_some()));
        }
        f.displayers.push(d);
        return f;
    }
    let Some(label) = starter.preset(cx.inlets_inside.is_some()) else {
        return f;
    };
    // a room's walls would hide its sections
    if starter != Starter::Pressure && starter.ventilation().is_none() {
        f.displayers.push(fluidcraft_api::scenes::grey_part(cx.inlets_inside.is_some()));
    }
    if let Some((_, make)) = presets(cx).into_iter().find(|(l, _)| *l == label) {
        f.displayers.push(make());
    }
    f
}

/// A view's name in X/Y/Z terms: where the camera looks along, and which axis is up on the
/// screen.
pub fn view_label(v: &View) -> &'static str {
    match v {
        View::Iso => "Iso: from −X, +Y, +Z (Z up)",
        View::Front => "Looking along +X (Z up)",
        View::Back => "Looking along −X (Z up)",
        View::Left => "Looking along −Y (Z up)",
        View::Right => "Looking along +Y (Z up)",
        View::Top => "Looking along −Z (Y up)",
        View::Bottom => "Looking along +Z (Y up)",
        View::Custom { .. } => "Custom camera (X, Y, Z)",
    }
}

/// The scene's view: a preset along an axis, or a camera placed by its X, Y, Z. `current` is the
/// open scene's camera now, for "Use the current view".
pub fn view_picker(ui: &mut egui::Ui, v: &mut View, current: Option<View>, cx: &Context) {
    ui.vertical(|ui| {
        crate::app::in_row(ui, |ui| {
            egui::ComboBox::from_id_salt("scene_view").selected_text(view_label(v)).width(crate::app::room(ui).min(220.0)).show_ui(ui, |ui| {
                for o in [View::Iso, View::Front, View::Back, View::Left, View::Right, View::Top, View::Bottom] {
                    ui.selectable_value(v, o, view_label(&o));
                }
                let custom = matches!(v, View::Custom { .. });
                if ui.selectable_label(custom, view_label(&View::Custom { eye: [0.0; 3], target: [0.0; 3], up: [0.0; 3] })).clicked() && !custom {
                    *v = current.unwrap_or_else(|| {
                        let c = cx.centre;
                        let l = 4.0 * cx.size.max(1e-6);
                        View::Custom { eye: [c[0] - l, c[1] + l, c[2] + 0.8 * l], target: c, up: [0.0, 0.0, 1.0] }
                    });
                }
            });
            let r = ui.add_enabled(current.is_some(), egui::Button::new("Use the current view"));
            let r = r.on_hover_text("Store how the open scene is turned and zoomed now as its camera (X, Y, Z of the eye, the point looked at and the up direction)");
            let r = r.on_disabled_hover_text("Open the scene (on a graphics card) to take its camera");
            if r.clicked() {
                if let Some(c) = current {
                    *v = c;
                }
            }
        });
        if let View::Custom { eye, target, up } = v {
            let step = 0.01 * cx.size.max(1e-6);
            egui::Grid::new("custom_camera").num_columns(2).show(ui, |ui| {
                ui.label("Camera at");
                crate::xyz::point(ui, eye, step);
                ui.end_row();
                ui.label("Looking at");
                crate::xyz::point(ui, target, step);
                ui.end_row();
                ui.label("Up on screen");
                crate::xyz::direction(ui, up);
                ui.end_row();
            });
        }
    });
}

fn xyz(ui: &mut egui::Ui, p: &mut [f64; 3], speed: f64) {
    crate::xyz::point(ui, p, speed);
}

/// A direction: +X … −Z buttons and the three numbers.
fn normal(ui: &mut egui::Ui, n: &mut [f64; 3]) {
    crate::xyz::direction(ui, n);
}

/// Pick a field (and its component) from the catalog; `vectors` limits it to vector fields.
pub(crate) fn field_picker(ui: &mut egui::Ui, id: &str, f: &mut FieldRef, cx: &Context, vectors: bool, components: bool) {
    let info = cx.catalog.iter().find(|i| i.name == f.name);
    crate::app::in_row(ui, |ui| {
        let text = match info {
            Some(i) if !i.unit.is_empty() => format!("{} [{}]", i.name, i.unit),
            Some(i) => i.name.clone(),
            None if f.name.is_empty() => "choose a field".to_string(),
            None => format!("{} (not in this solution)", f.name),
        };
        egui::ComboBox::from_id_salt(id).selected_text(text).width(crate::app::room(ui).min(170.0)).show_ui(ui, |ui| {
            for (origin, heading) in [(Origin::Solver, "From the solver"), (Origin::Derived, "Derived"), (Origin::Function, "Field functions")] {
                let mut first = true;
                for i in cx.catalog.iter().filter(|i| i.origin == origin && (!vectors || i.kind == FieldKind::Vector)) {
                    if first {
                        ui.label(RichText::new(heading).weak().small());
                        first = false;
                    }
                    let label = if i.unit.is_empty() { i.name.clone() } else { format!("{} [{}]", i.name, i.unit) };
                    let r = ui.add_enabled(i.error.is_none(), egui::Button::selectable(f.name == i.name, label));
                    let r = match &i.error {
                        Some(e) => r.on_disabled_hover_text(e),
                        None => r.on_hover_text(&i.description),
                    };
                    if r.clicked() {
                        f.name = i.name.clone();
                        if !i.components().contains(&f.component) {
                            f.component = Component::Magnitude;
                        }
                    }
                }
            }
        });
        if components {
            if let Some(i) = info.filter(|i| i.kind != FieldKind::Scalar) {
                let label = |c: Component| c.suffix().unwrap_or("magnitude");
                egui::ComboBox::from_id_salt((id, "component")).selected_text(label(f.component)).width(80.0).show_ui(ui, |ui| {
                    for c in i.components() {
                        ui.selectable_value(&mut f.component, *c, label(*c));
                    }
                });
            }
        }
    });
}

fn surfaces_picker(ui: &mut egui::Ui, names: &mut Vec<String>, cx: &Context) {
    picker(ui, names, cx, true);
}

/// Walls, derived parts and physics zones to pick; `lines` also offers line and point probes.
fn picker(ui: &mut egui::Ui, names: &mut Vec<String>, cx: &Context, lines: bool) {
    let toggle = |ui: &mut egui::Ui, names: &mut Vec<String>, s: &str, text: RichText| {
        let mut on = names.iter().any(|n| n == s);
        if ui.checkbox(&mut on, text).changed() {
            if on {
                names.push(s.to_string());
            } else {
                names.retain(|n| n != s);
            }
        }
    };
    ui.vertical(|ui| {
        let derived = |n: &String| cx.parts.iter().any(|p| p.0 == *n);
        let mut all = names.is_empty();
        if ui.checkbox(&mut all, "every wall (the parts)").changed() && all {
            names.clear();
        }
        if !all || names.iter().any(|n| !derived(n)) {
            for s in cx.surfaces {
                toggle(ui, names, s, RichText::new(s));
            }
            if cx.surfaces.is_empty() {
                ui.weak("the walls are listed once the case has run");
            }
        }
        let offered: Vec<&(String, &str, bool)> = cx.parts.iter().filter(|p| lines || p.2).collect();
        if !offered.is_empty() {
            let zones = offered.iter().any(|p| p.1 == ZONE);
            ui.label(RichText::new(if zones { "Derived parts and physics zones" } else { "Derived parts" }).weak().small());
            for (n, label, _) in offered {
                toggle(ui, names, n, RichText::new(format!("{n}  ({})", label.to_lowercase())));
            }
        } else {
            crate::app::note(ui, RichText::new("derived parts (planes, spheres, lines, ...) made under Derived parts show here").weak());
        }
    });
}

fn seeds_ui(ui: &mut egui::Ui, s: &mut Seeds, cx: &Context) {
    let c = cx.centre;
    let l = cx.size.max(1e-6);
    let kind = |s: &Seeds| match s {
        Seeds::Line { .. } => "Line",
        Seeds::Plane { .. } => "Plane",
        Seeds::Sphere { .. } => "Sphere",
        Seeds::Surfaces { .. } => "Part surfaces",
    };
    ui.vertical(|ui| {
        egui::ComboBox::from_id_salt("seeds").selected_text(kind(s)).show_ui(ui, |ui| {
            let x = c[0] - 0.75 * l;
            let options = [
                Seeds::Line { from: [x, c[1] - 0.75 * l, c[2]], to: [x, c[1] + 0.75 * l, c[2]], count: 20 },
                Seeds::Plane { origin: [x, c[1], c[2]], normal: [1.0, 0.0, 0.0], size: 1.5 * l, count: 8 },
                Seeds::Sphere { centre: [x, c[1], c[2]], radius: 0.25 * l, count: 50 },
                Seeds::Surfaces { names: vec![], count: 100 },
            ];
            for o in options {
                if ui.selectable_label(kind(s) == kind(&o), kind(&o)).clicked() && kind(s) != kind(&o) {
                    *s = o;
                }
            }
        });
        let step = 0.01 * l;
        match s {
            Seeds::Line { from, to, count } => {
                ui.label("from");
                xyz(ui, from, step);
                ui.label("to");
                xyz(ui, to, step);
                ui.add(egui::DragValue::new(count).range(1..=2000).prefix("seeds "));
            }
            Seeds::Plane { origin, normal: n, size, count } => {
                ui.label("centre");
                xyz(ui, origin, step);
                ui.label("normal");
                normal(ui, n);
                ui.add(crate::xyz::dragged(size, "m", step).range(0.0..=f64::MAX).prefix("width "));
                ui.add(egui::DragValue::new(count).range(1..=200).prefix("grid ").suffix(" × same"));
            }
            Seeds::Sphere { centre, radius, count } => {
                ui.label("centre");
                xyz(ui, centre, step);
                ui.add(crate::xyz::dragged(radius, "m", step).range(0.0..=f64::MAX).prefix("radius "));
                ui.add(egui::DragValue::new(count).range(1..=5000).prefix("seeds "));
            }
            Seeds::Surfaces { names, count } => {
                surfaces_picker(ui, names, cx);
                ui.add(egui::DragValue::new(count).range(1..=5000).prefix("about ").suffix(" seeds"));
            }
        }
    });
}

fn shape_ui(ui: &mut egui::Ui, shape: &mut Shape, cx: &Context) {
    let step = 0.01 * cx.size.max(1e-6);
    match shape {
        Shape::Surfaces { names } => {
            field(ui, "Surfaces");
            surfaces_picker(ui, names, cx);
            ui.end_row();
        }
        Shape::Model { path, placement } => {
            field(ui, "File").on_hover_text("A Wavefront OBJ (with its .mtl colours) or an STL file, for show only: it takes no part in the simulation");
            crate::app::in_row(ui, |ui| {
                let shown = if path.as_os_str().is_empty() {
                    "(none)".to_string()
                } else {
                    path.file_name().map_or_else(|| path.display().to_string(), |f| f.to_string_lossy().into_owned())
                };
                ui.label(shown).on_hover_text(path.display().to_string());
                if ui.button("Choose…").clicked() {
                    if let Some(p) = rfd::FileDialog::new().add_filter("3D model", &["obj", "OBJ", "stl", "STL"]).pick_file() {
                        *path = p;
                    }
                }
            });
            ui.end_row();
            if !path.as_os_str().is_empty() && !path.exists() {
                field(ui, "");
                ui.colored_label(WARN, "the file is not there");
                ui.end_row();
            }
            field(ui, "Scale").on_hover_text("file units to metres, e.g. 0.001 for a model in millimetres");
            ui.add(egui::DragValue::new(&mut placement.scale).speed(0.001).range(1e-9..=1e9).suffix(" ×"));
            ui.end_row();
            field(ui, "Turn").on_hover_text("degrees about X, then Y, then Z");
            crate::app::in_row(ui, |ui| {
                for (k, axis) in ["X ", "Y ", "Z "].iter().enumerate() {
                    ui.add(egui::DragValue::new(&mut placement.rotate[k]).speed(1.0).range(-360.0..=360.0).prefix(*axis).suffix("°"));
                }
            });
            ui.end_row();
            field(ui, "Move").on_hover_text("added after scaling and turning, m");
            xyz(ui, &mut placement.translate, step);
            ui.end_row();
        }
        Shape::Section { origin, normal: n } => {
            crate::xyz::plane(ui, origin, n, step);
            field(ui, "");
            ui.weak("More planes in a row: a plane under Derived parts").on_hover_text(
                "For a row of parallel planes, a sample grid, or one plane used in several scenes: make it under Derived parts and pick it in a Surfaces displayer.",
            );
            ui.end_row();
        }
        Shape::Isosurface { field: f, value } => {
            field(ui, "Field");
            field_picker(ui, "iso_field", f, cx, false, true);
            ui.end_row();
            field(ui, "Value");
            let unit = cx.catalog.iter().find(|i| i.name == f.name).map_or(String::new(), |i| i.unit.clone());
            let speed = 0.01 * value.abs().max(1e-6);
            ui.add(crate::xyz::dragged(value, &unit, speed));
            ui.end_row();
        }
        Shape::Streamlines { field: f, seeds, direction, max_length, step: dt, max_steps } => {
            field(ui, "Follows");
            let mut r = FieldRef::new(f.clone());
            field_picker(ui, "stream_field", &mut r, cx, true, false);
            *f = r.name;
            ui.end_row();
            field(ui, "Seeds");
            seeds_ui(ui, seeds, cx);
            ui.end_row();
            field(ui, "Direction");
            crate::app::in_row(ui, |ui| {
                ui.selectable_value(direction, StreamDirection::Both, "both ways");
                ui.selectable_value(direction, StreamDirection::Forward, "forward (with the field)");
                ui.selectable_value(direction, StreamDirection::Backward, "backward (against it)");
            });
            ui.end_row();
            field(ui, "Longest line");
            length_or_auto(ui, max_length, step, "twice the domain's diagonal");
            ui.end_row();
            field(ui, "Integration step").on_hover_text("How far each step goes, as a fraction of the local cell size. Smaller is more accurate near walls and vortices, and slower. (STAR-CCM+: initial/max step; Fluent: step size)");
            crate::app::in_row(ui, |ui| {
                let mut auto = *dt == 0.0;
                if ui.checkbox(&mut auto, "automatic").on_hover_text("0.3 of a cell").changed() {
                    *dt = if auto { 0.0 } else { 0.3 };
                }
                if !auto {
                    ui.add(egui::DragValue::new(dt).speed(0.005).range(0.01..=2.0).max_decimals(3).suffix(" of a cell"));
                }
            });
            ui.end_row();
            field(ui, "Most steps").on_hover_text("A line stops after this many steps even if it is shorter than the longest line (STAR-CCM+: maximum steps)");
            crate::app::in_row(ui, |ui| {
                let mut auto = *max_steps == 0;
                if ui.checkbox(&mut auto, "automatic").on_hover_text("10 000 steps").changed() {
                    *max_steps = if auto { 0 } else { 10_000 };
                }
                if !auto {
                    ui.add(egui::DragValue::new(max_steps).speed(50.0).range(10..=1_000_000));
                }
            });
            ui.end_row();
        }
        Shape::SurfaceStreamlines { field: f, on, count, direction, max_length } => {
            field(ui, "Follows");
            let mut r = FieldRef::new(f.clone());
            field_picker(ui, "surface_stream_field", &mut r, cx, true, false);
            *f = r.name;
            ui.end_row();
            field(ui, "Along");
            picker(ui, on, cx, false);
            ui.end_row();
            field(ui, "Lines");
            ui.add(egui::DragValue::new(count).range(1..=5000).prefix("about ")).on_hover_text("spread evenly over the surfaces by area");
            ui.end_row();
            field(ui, "Direction");
            crate::app::in_row(ui, |ui| {
                ui.selectable_value(direction, StreamDirection::Both, "both ways");
                ui.selectable_value(direction, StreamDirection::Forward, "forward (with the field)");
                ui.selectable_value(direction, StreamDirection::Backward, "backward (against it)");
            });
            ui.end_row();
            field(ui, "Longest line");
            length_or_auto(ui, max_length, step, "twice the size of the surfaces");
            ui.end_row();
        }
        Shape::Vectors { field: f, at, scale, spacing, solid, projected, uniform } => {
            field(ui, "Arrows of");
            let mut r = FieldRef::new(f.clone());
            field_picker(ui, "vector_field", &mut r, cx, true, false);
            *f = r.name;
            ui.end_row();
            field(ui, "On");
            ui.vertical(|ui| {
                crate::app::in_row(ui, |ui| {
                    let plane = matches!(at, VectorSites::Section { .. });
                    if ui.selectable_label(plane, "a plane").clicked() && !plane {
                        *at = VectorSites::Section { origin: cx.centre, normal: [0.0, 0.0, 1.0] };
                    }
                    if ui.selectable_label(!plane, "surfaces").clicked() && plane {
                        *at = VectorSites::Surfaces { names: vec![] };
                    }
                });
                match at {
                    VectorSites::Section { origin, normal: n } => {
                        xyz(ui, origin, step);
                        normal(ui, n);
                    }
                    VectorSites::Surfaces { names } => surfaces_picker(ui, names, cx),
                }
            });
            ui.end_row();
            field(ui, "Arrow length");
            crate::app::in_row(ui, |ui| {
                let mut auto = *scale == 0.0;
                if ui.checkbox(&mut auto, "automatic").changed() {
                    *scale = if auto { 0.0 } else { 0.05 * cx.size.max(1e-6) / cx.speed.max(1e-9) };
                }
                if !auto {
                    let speed = 0.001 * scale.abs().max(1e-6);
                    ui.add(egui::DragValue::new(scale).speed(speed).range(0.0..=f64::MAX).suffix(" s (m per m/s)"));
                }
            });
            ui.end_row();
            field(ui, "Spacing");
            length_or_auto(ui, spacing, step, "about 40 arrows across");
            ui.end_row();
            field(ui, "Arrows").on_hover_text("STAR-CCM+: glyph 2D/3D arrow, vector projection, uniform length");
            crate::app::in_row(ui, |ui| {
                ui.checkbox(solid, "3D").on_hover_text("cones on shafts, lit like surfaces, instead of lines");
                ui.checkbox(projected, "in the plane only").on_hover_text("drop the part across the plane (or out of the surface): shows the flow in the plane");
                ui.checkbox(uniform, "same length").on_hover_text("every arrow equally long, so slow regions show their direction too; colour by the field to see its size");
            });
            ui.end_row();
        }
        Shape::ParticleTracks { injectors, tracks, parcels } => {
            field(ui, "Show");
            crate::app::in_row(ui, |ui| {
                ui.checkbox(tracks, "paths").on_hover_text("the paths of the tracked parcels (as many as the particle model keeps)");
                ui.checkbox(parcels, "parcels now").on_hover_text("transient runs: the parcels in the flow at this moment, as small crosses");
            });
            ui.end_row();
            field(ui, "Injectors");
            ui.weak(if injectors.is_empty() { "all".to_string() } else { injectors.join(", ") })
                .on_hover_text("whose particles are drawn; name some in the scene's settings (object.set) to show only theirs");
            ui.end_row();
        }
        Shape::Threshold { field: f, min, max } => {
            field(ui, "Field");
            field_picker(ui, "threshold_field", f, cx, false, true);
            ui.end_row();
            field(ui, "Between");
            crate::app::in_row(ui, |ui| {
                let s = 0.01 * min.abs().max(max.abs()).max(1e-6);
                ui.add(egui::DragValue::new(min).speed(s));
                ui.label("and");
                ui.add(egui::DragValue::new(max).speed(s));
            });
            ui.end_row();
        }
    }
}

/// A length where 0 means automatic.
fn length_or_auto(ui: &mut egui::Ui, v: &mut f64, step: f64, auto_means: &str) {
    crate::app::in_row(ui, |ui| {
        let mut auto = *v == 0.0;
        if ui.checkbox(&mut auto, "automatic").on_hover_text(auto_means).changed() {
            *v = if auto { 0.0 } else { 100.0 * step };
        }
        if !auto {
            ui.add(crate::xyz::dragged(v, "m", step).range(0.0..=f64::MAX));
        }
    });
}

/// How a colour bar writes its numbers: Auto, a number of decimals, or powers of ten.
fn number_format_ui(ui: &mut egui::Ui, f: &mut NumberFormat) {
    crate::app::in_row(ui, |ui| {
        let label = match f {
            NumberFormat::Auto => "Auto".to_string(),
            NumberFormat::Fixed(n) => format!("Fixed, {n} decimals"),
            NumberFormat::Scientific(n) => format!("Scientific, {n} decimals"),
        };
        egui::ComboBox::from_id_salt("number_format").selected_text(label).show_ui(ui, |ui| {
            if ui.selectable_label(f.is_auto(), "Auto").on_hover_text("plain numbers, powers of ten for very large and small ones").clicked() {
                *f = NumberFormat::Auto;
            }
            if ui.selectable_label(matches!(f, NumberFormat::Fixed(_)), "Fixed").on_hover_text("a set number of decimals: 12.35").clicked() && !matches!(f, NumberFormat::Fixed(_)) {
                *f = NumberFormat::Fixed(2);
            }
            if ui.selectable_label(matches!(f, NumberFormat::Scientific(_)), "Scientific").on_hover_text("a power of ten: 1.23e1").clicked() && !matches!(f, NumberFormat::Scientific(_)) {
                *f = NumberFormat::Scientific(2);
            }
        });
        if let NumberFormat::Fixed(n) | NumberFormat::Scientific(n) = f {
            ui.add(egui::DragValue::new(n).range(0..=8).suffix(" decimals"));
        }
    });
}

/// The unit the numbers of `scale` for field `f`, whose own unit is `own`, are read in on the
/// picture, as its drawing takes it.
fn read_in(own: &str, f: &FieldRef, scale: &ColorScaleSpec) -> ShownAs {
    let asked = Some(scale.unit.trim()).filter(|u| !u.is_empty()).unwrap_or_else(|| units::shown_in(own));
    let shown = units::in_unit(own, f.is_temperature(), asked).ok().filter(|s| !(scale.log && s.is_shifted()));
    shown.unwrap_or_else(|| ShownAs::own(own))
}

/// The range a scale starts from when it becomes a fixed one: what its colour bar spans now, out to
/// round numbers of the unit it is read in; before there is a picture 0 to 100 °C for a temperature,
/// and up to the inlet's speed for the rest.
fn fixed_range(cx: &Context, f: &FieldRef, scale: &ColorScaleSpec, shown: &ShownAs) -> RangeSpec {
    let title = Some(scale.title.trim()).filter(|t| !t.is_empty()).map_or_else(|| f.label(), str::to_string);
    let Some((_, lo, hi)) = cx.ranges.iter().find(|r| r.0 == title && r.2 > r.1) else {
        let (min, max) = if f.is_temperature() { (273.15, 373.15) } else { (0.0, cx.speed.max(1.0)) };
        return RangeSpec::Fixed { min, max };
    };
    let (lo, hi) = (shown.of(*lo), shown.of(*hi));
    let step = fluidcraft_post::colormap::nice_step(0.02 * (hi - lo));
    RangeSpec::Fixed { min: shown.si((lo / step + 1e-6).floor() * step), max: shown.si((hi / step - 1e-6).ceil() * step) }
}

/// The button of a colour. egui takes a colour through hue and saturation and back each time it
/// draws one, which moves the last digit of some, so only what is picked is written.
fn colour_button(ui: &mut egui::Ui, rgb: &mut [f32; 3]) {
    let mut c = *rgb;
    if ui.color_edit_button_rgb(&mut c).changed() {
        *rgb = c;
    }
}

fn color_ui(ui: &mut egui::Ui, c: &mut ColorBy, cx: &Context) {
    field(ui, "Colour by");
    crate::app::in_row(ui, |ui| {
        let by_field = matches!(c, ColorBy::Field { .. });
        if ui.selectable_label(!by_field, "one colour").clicked() && by_field {
            *c = ColorBy::default();
        }
        if ui.selectable_label(by_field, "a field").clicked() && !by_field {
            *c = colored("Velocity", Component::Magnitude, Colormap::BlueRed);
        }
    });
    ui.end_row();
    match c {
        ColorBy::Solid { rgb } => {
            field(ui, "Colour");
            colour_button(ui, rgb);
            ui.end_row();
        }
        ColorBy::Field { field: f, scale } => {
            field(ui, "Field");
            field_picker(ui, "color_field", f, cx, false, true);
            ui.end_row();
            // (a plain number has no other unit)
            let own = cx.catalog.iter().find(|i| i.name == f.name).map(|i| i.unit.as_str()).unwrap_or_default();
            if !own.is_empty() {
                field(ui, "Display unit")
                    .on_hover_text("What the colour bar and the value under the pointer are read in. Without one of its own it is the preferred unit (Settings > Units)");
                let mut unit = Some(scale.unit.clone()).filter(|u| !u.trim().is_empty());
                let mut state = (false, false);
                crate::app::display_unit_row(ui, &format!("colour bar {:?}", ui.scope_id()), &mut unit, (own, f.is_temperature()), &mut state);
                if state.1 {
                    scale.unit = unit.unwrap_or_default();
                }
                ui.end_row();
            }
            let shown = read_in(own, f, scale);
            field(ui, "Colour map");
            crate::app::in_row(ui, |ui| {
                egui::ComboBox::from_id_salt("colormap").selected_text(scale.map.label()).show_ui(ui, |ui| {
                    for m in Colormap::ALL {
                        let label = m.label();
                        ui.selectable_value(&mut scale.map, m, label);
                    }
                    if let Colormap::Custom(_) = &scale.map {
                        let _ = ui.selectable_label(true, scale.map.label());
                    }
                });
                if ui.button("Import CSV…").on_hover_text("A colour map from a file: a row per colour, value then red, green, blue (0 to 1, or 0 to 255)").clicked() {
                    if let Some(p) = rfd::FileDialog::new().add_filter("CSV", &["csv", "txt"]).pick_file() {
                        match std::fs::read_to_string(&p).map_err(|e| e.to_string()).and_then(|t| fluidcraft_case::scene::colormap_from_csv(&t)) {
                            Ok(stops) => scale.map = Colormap::Custom(stops),
                            Err(e) => {
                                ui.ctx().data_mut(|d| d.insert_temp(egui::Id::unique("colormap_import_error"), format!("{}: {e}", p.display())));
                            }
                        }
                    }
                }
            });
            ui.end_row();
            if let Some(e) = ui.ctx().data(|d| d.get_temp::<String>(egui::Id::unique("colormap_import_error"))) {
                ui.label("");
                crate::app::in_row(ui, |ui| {
                    ui.colored_label(WARN, e);
                    if ui.small_button("×").clicked() {
                        ui.ctx().data_mut(|d| d.remove::<String>(egui::Id::unique("colormap_import_error")));
                    }
                });
                ui.end_row();
            }
            field(ui, "Colour range");
            ui.vertical(|ui| {
                crate::app::in_row(ui, |ui| {
                    let now = fixed_range(cx, f, scale, &shown);
                    let r = &mut scale.range;
                    if ui.selectable_label(*r == RangeSpec::Auto, "whole solution").clicked() {
                        *r = RangeSpec::Auto;
                    }
                    if ui.selectable_label(*r == RangeSpec::Visible, "what is shown").clicked() {
                        *r = RangeSpec::Visible;
                    }
                    if ui.selectable_label(matches!(r, RangeSpec::Fixed { .. }), "fixed").clicked() && !matches!(r, RangeSpec::Fixed { .. }) {
                        *r = now;
                    }
                });
                if let RangeSpec::Fixed { min, max } = &mut scale.range {
                    crate::app::in_row(ui, |ui| {
                        let speed = 0.01 * shown.of(*min).abs().max(shown.of(*max).abs()).max(1e-6);
                        for (v, before) in [(&mut *min, "from "), (&mut *max, "to ")] {
                            // (what is read back from the unit differs in the last digits)
                            let mut x = shown.of(*v);
                            if (x - x.round()).abs() < 1e-9 * x.abs().max(1.0) {
                                x = x.round();
                            }
                            if ui.add(egui::DragValue::new(&mut x).speed(speed).prefix(before)).changed() {
                                *v = shown.si(x);
                            }
                        }
                        if !shown.unit.is_empty() {
                            ui.label(&shown.unit);
                        }
                    });
                    if *min >= *max {
                        ui.colored_label(WARN, "the first number must be smaller");
                    }
                }
            });
            ui.end_row();
            field(ui, "Fill").on_hover_text("STAR-CCM+: the scalar displayer's fill mode");
            crate::app::in_row(ui, |ui| {
                ui.selectable_value(&mut scale.fill, Fill::Smooth, Fill::Smooth.label())
                    .on_hover_text("blend the cell values across the cells for a smooth picture (the usual way to show results)");
                ui.selectable_value(&mut scale.fill, Fill::CellValues, Fill::CellValues.label())
                    .on_hover_text("each cell in its own colour: exactly the values the solver holds, so the cells show");
            });
            ui.end_row();
            field(ui, "Bands");
            crate::app::in_row(ui, |ui| {
                let mut banded = scale.levels > 0;
                if ui.checkbox(&mut banded, "in bands").on_hover_text("distinct colour bands instead of a smooth gradient (contours)").changed() {
                    scale.levels = if banded { 12 } else { 0 };
                }
                if banded {
                    ui.add(egui::DragValue::new(&mut scale.levels).range(2..=64).suffix(" bands"));
                }
            });
            ui.end_row();
            field(ui, "Log scale");
            crate::app::in_row(ui, |ui| {
                ui.checkbox(&mut scale.log, "").on_hover_text("equal steps for each factor of 10; positive values only");
                ui.checkbox(&mut scale.reversed, "reversed").on_hover_text("run the colours the other way");
            });
            ui.end_row();
            field(ui, "Contour lines")
                .on_hover_text("Thin dark lines where the value crosses each band edge, or ten steps on smooth colours (STAR-CCM+: contour style with lines)");
            ui.checkbox(&mut scale.contour_lines, "");
            ui.end_row();
            field(ui, "Colour bar").on_hover_text("The legend under the scene (STAR-CCM+: colour bar; Fluent: colormap)");
            ui.checkbox(&mut scale.hide_bar, "hide").on_hover_text("colour by the field but draw no bar, e.g. when another displayer's bar already says it");
            ui.end_row();
            if !scale.hide_bar {
                field(ui, "Bar title");
                ui.add(egui::TextEdit::singleline(&mut scale.title).hint_text(f.label()).desired_width(200.0))
                    .on_hover_text("empty = the field's name; the unit is added in brackets");
                ui.end_row();
                field(ui, "Numbers on bar");
                crate::app::in_row(ui, |ui| {
                    let mut auto = scale.labels == 0;
                    if ui.checkbox(&mut auto, "automatic").on_hover_text("as many round numbers as fit").changed() {
                        scale.labels = if auto { 0 } else { 5 };
                    }
                    if !auto {
                        ui.add(egui::DragValue::new(&mut scale.labels).range(2..=30).prefix("about "));
                    }
                });
                ui.end_row();
                field(ui, "Number format");
                number_format_ui(ui, &mut scale.format);
                ui.end_row();
                field(ui, "Bar direction").on_hover_text("Which way the colour bar runs; automatic = along the width at the bottom of the view, in a column in saved pictures");
                crate::app::in_row(ui, |ui| {
                    ui.selectable_value(&mut scale.orientation, None, "automatic");
                    ui.selectable_value(&mut scale.orientation, Some(BarOrientation::Horizontal), "Horizontal").on_hover_text("values run along the picture's width");
                    ui.selectable_value(&mut scale.orientation, Some(BarOrientation::Vertical), "Vertical").on_hover_text("values run along the picture's height, the smallest at the last row");
                });
                ui.end_row();
                field(ui, "Bar place").on_hover_text("Where the middle of the bar sits, as fractions of the picture from its first pixel (as an annotation's)");
                crate::app::in_row(ui, |ui| {
                    let mut own = scale.anchor.is_some();
                    if ui.checkbox(&mut own, "own place").on_hover_text("off = where the view puts it").changed() {
                        scale.anchor = own.then_some(if scale.orientation == Some(BarOrientation::Vertical) { [0.9, 0.5] } else { [0.5, 0.92] });
                    }
                    if let Some(a) = &mut scale.anchor {
                        ui.add(egui::DragValue::new(&mut a[0]).speed(0.005).range(0.0..=1.0).max_decimals(2).prefix("Width fraction "));
                        ui.add(egui::DragValue::new(&mut a[1]).speed(0.005).range(0.0..=1.0).max_decimals(2).prefix("Height fraction "));
                    }
                });
                ui.end_row();
            }
        }
    }
}

fn displayer_ui(ui: &mut egui::Ui, d: &mut Displayer, cx: &Context) {
    let wide = ui.clip_rect().width();
    egui::Grid::new("displayer").num_columns(2).max_col_width(wide).striped(true).spacing([12.0, 6.0]).show(ui, |ui| {
        field(ui, "Name");
        ui.text_edit_singleline(&mut d.name);
        ui.end_row();
        field(ui, "Shape");
        ui.label(d.shape.label());
        ui.end_row();
        shape_ui(ui, &mut d.shape, cx);
        if matches!(d.shape, Shape::Model { .. }) {
            // a model shows its own colours; this one is for faces without a material
            field(ui, "Colour").on_hover_text("for faces without a material, and STL files; OBJ files keep their own colours");
            if !matches!(d.color, ColorBy::Solid { .. }) {
                d.color = ColorBy::default();
            }
            if let ColorBy::Solid { rgb } = &mut d.color {
                colour_button(ui, rgb);
            }
            ui.end_row();
        } else {
            color_ui(ui, &mut d.color, cx);
        }
        field(ui, "Opacity");
        ui.add(egui::Slider::new(&mut d.opacity, 0.05..=1.0));
        ui.end_row();
        field(ui, "Clip planes");
        ui.checkbox(&mut d.clipped, "Clipped").on_hover_text("the scene's clip planes hide part of it; off draws it whole");
        ui.end_row();
        displayer_mirror_row(ui, d, cx);
        if matches!(d.shape, Shape::Isosurface { .. }) {
            field(ui, "Smooth geometry").on_hover_text("Rounds of smoothing of the surface's shape, so it loses the mesh's staircase (Taubin: it does not shrink). 0 draws the surface as the mesh gives it. Colours and values are not changed.");
            ui.add(egui::DragValue::new(&mut d.smooth_geometry).range(0..=50).speed(0.2).suffix(" rounds"));
            ui.end_row();
        }
        if matches!(d.shape, Shape::Surfaces { .. } | Shape::Section { .. } | Shape::Threshold { .. }) {
            field(ui, "Cell edges");
            ui.checkbox(&mut d.edges, "").on_hover_text("draw the mesh on top of the colours");
            ui.end_row();
        }
        if matches!(d.shape, Shape::Streamlines { .. } | Shape::SurfaceStreamlines { .. } | Shape::Vectors { .. } | Shape::Surfaces { .. }) {
            field(ui, "Line width").on_hover_text("Width of lines on screen in pixels: streamlines, arrows, and line probes or outlines among the surfaces");
            crate::app::in_row(ui, |ui| {
                let mut auto = d.line_width == 0.0;
                if ui.checkbox(&mut auto, "automatic").changed() {
                    d.line_width = if auto { 0.0 } else { 2.0 };
                }
                if !auto {
                    ui.add(egui::DragValue::new(&mut d.line_width).speed(0.1).range(0.5..=12.0).max_decimals(1).suffix(" px"));
                }
            });
            ui.end_row();
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn info(name: &str, origin: Origin, kind: FieldKind) -> FieldInfo {
        FieldInfo { name: name.into(), unit: "m/s".into(), kind, origin, description: String::new(), error: None }
    }

    #[test]
    fn presets_are_placed_around_the_part_and_named_apart() {
        let catalog = [info("Velocity", Origin::Solver, FieldKind::Vector), info("Water fraction", Origin::Solver, FieldKind::Scalar)];
        let cx = Context {
            catalog: &catalog,
            surfaces: &[],
            parts: &[],
            centre: [1.0, 2.0, 3.0],
            size: 2.0,
            speed: 10.0,
            domain: None,
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        let ps = presets(&cx);
        assert!(ps.iter().any(|(l, _)| l.starts_with("Free surface")), "water fraction gives the free-surface preset");
        let mut ds: Vec<Displayer> = vec![];
        for (_, make) in &ps {
            let mut d = make();
            d.name = unique(&ds, &d.name);
            ds.push(d);
        }
        let Shape::Section { origin, .. } = &ds[0].shape else { panic!() };
        assert_eq!(*origin, [1.0, 2.0, 3.0]);
        let Shape::Streamlines { seeds: Seeds::Line { from, .. }, .. } = &ds[2].shape else { panic!() };
        assert!(from[0] < 1.0, "seeds upstream of the part: {from:?}");
        assert!(matches!(ds[3].shape, Shape::SurfaceStreamlines { .. }), "constrained streamlines on the part");
        let Shape::Isosurface { value, .. } = &ds[4].shape else { panic!() };
        assert!((value - 0.25 * 25.0).abs() < 1e-9);
        let again = unique(&ds, "Streamlines");
        assert_eq!(again, "Streamlines 2");
        ds.push(Displayer::new(again, Shape::Surfaces { names: vec![] }, ColorBy::default()));
        assert_eq!(unique(&ds, "Streamlines 2"), "Streamlines 3");
    }

    #[test]
    fn the_flow_inside_a_part_is_seen_through_its_walls_from_its_inlets() {
        let catalog = [info("Velocity", Origin::Solver, FieldKind::Vector)];
        let inlets = ["Pipe/Opening 1".to_string()];
        let around = Context {
            catalog: &catalog,
            surfaces: &[],
            parts: &[],
            centre: [0.0; 3],
            size: 1.0,
            speed: 5.0,
            domain: None,
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        for (inlets_inside, opacity) in [(None, 1.0), (Some(&inlets[..]), 0.15), (Some(&[][..]), 0.15)] {
            let cx = Context { inlets_inside, ..around };
            for s in [Starter::Streamlines, Starter::StreamlineScene] {
                let f = new_scene(&cx, s);
                let [part, lines] = &f.displayers[..] else { panic!("{s:?}: {f:?}") };
                assert_eq!(part.opacity, opacity);
                let Shape::Streamlines { seeds, .. } = &lines.shape else { panic!("{lines:?}") };
                match inlets_inside {
                    None => assert!(matches!(seeds, Seeds::Line { .. })),
                    Some([]) => assert!(matches!(seeds, Seeds::Sphere { .. })),
                    Some(i) => assert!(matches!(seeds, Seeds::Surfaces { names, .. } if names == i)),
                }
            }
            assert_eq!(new_scene(&cx, Starter::Scalar).displayers[0].opacity, opacity);
        }
    }

    #[test]
    fn every_new_field_scene_starts_from_its_preset_with_the_part_beside_it() {
        let mut catalog = vec![
            info("Velocity", Origin::Solver, FieldKind::Vector),
            info("Water fraction", Origin::Solver, FieldKind::Scalar),
            info("Mach number", Origin::Solver, FieldKind::Scalar),
            info("Schlieren", Origin::Solver, FieldKind::Scalar),
        ];
        catalog.extend(VENTILATION_SECTIONS.iter().map(|v| info(v.0, Origin::Solver, FieldKind::Scalar)));
        let cx = Context {
            catalog: &catalog,
            surfaces: &[],
            parts: &[],
            centre: [0.0; 3],
            size: 1.0,
            speed: 5.0,
            domain: Some(([0.0; 3], [4.0, 3.0, 2.7])),
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        for s in Starter::ALL {
            let f = new_scene(&cx, s);
            match s {
                _ if s.is_generic() => assert!(!f.displayers.is_empty()),
                Starter::Empty => assert!(f.displayers.is_empty()),
                Starter::Pressure => assert!(matches!(f.displayers[..], [Displayer { shape: Shape::Surfaces { .. }, color: ColorBy::Field { .. }, .. }])),
                // a room's section alone, at seated head height
                _ if s.ventilation().is_some() => {
                    assert!(matches!(f.displayers[..], [Displayer { shape: Shape::Section { origin, .. }, .. }] if origin[2] == 1.1), "{s:?}");
                    assert!(!s.offered(&["Velocity", "Pressure"]), "{s:?} without its field");
                }
                _ => {
                    assert_eq!(f.displayers.len(), 2, "{s:?}: the part and the preset");
                    assert!(matches!(f.displayers[0].color, ColorBy::Solid { .. }));
                }
            }
        }
        assert!(!Starter::FreeSurface.offered(&["Velocity", "Pressure"]) && Starter::FreeSurface.offered(&["Water fraction"]));
        // the Mach number and the schlieren come with a gas that compresses (the density-based solver)
        for (s, field, map) in [(Starter::Mach, "Mach number", Colormap::BlueRed), (Starter::Schlieren, "Schlieren", Colormap::Grayscale)] {
            assert!(!s.offered(&["Velocity", "Pressure"]) && s.offered(&["Velocity", field]), "{s:?}");
            let f = new_scene(&cx, s);
            let ColorBy::Field { field: shown, scale } = &f.displayers[1].color else { panic!("{s:?}: {:?}", f.displayers[1].color) };
            assert_eq!((shown.name.as_str(), &scale.map), (field, &map), "{s:?}");
            assert!(matches!(f.displayers[1].shape, Shape::Section { .. }), "{s:?}");
        }
    }

    #[test]
    fn ticking_a_part_gives_it_its_own_displayer_and_unticking_takes_it_away() {
        let catalog = [info("Pressure", Origin::Solver, FieldKind::Scalar)];
        let surfaces = vec!["Hull".to_string(), "Deck".to_string()];
        let cx = Context {
            catalog: &catalog,
            surfaces: &surfaces,
            parts: &[],
            centre: [0.0; 3],
            size: 1.0,
            speed: 5.0,
            domain: None,
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        let mut f = FieldScene::default();
        f.displayers.push(Displayer::new("Walls", Shape::Surfaces { names: vec![] }, colored("Pressure", Component::Magnitude, Colormap::CoolWarm)));
        let names = |f: &FieldScene, i: usize| match &f.displayers[i].shape {
            Shape::Surfaces { names } => names.clone(),
            _ => panic!(),
        };
        let mut sel = 0;
        // every wall drawn: unticking Deck leaves the others by name
        set_part(&mut f, &cx, "Deck", false, false, &mut sel);
        assert_eq!(names(&f, 0), ["Hull"]);
        // ticking Deck again: a displayer of its own, coloured like the first
        set_part(&mut f, &cx, "Deck", false, true, &mut sel);
        assert_eq!((f.displayers.len(), sel, names(&f, 1)), (2, 1, vec!["Deck".to_string()]));
        assert_eq!(f.displayers[1].color, f.displayers[0].color);
        // unticking a part with a displayer of its own removes it
        set_part(&mut f, &cx, "Deck", false, false, &mut sel);
        assert_eq!((f.displayers.len(), sel), (1, 0));
    }

    #[test]
    fn a_melting_run_offers_its_melt_front() {
        let catalog = [info("Velocity", Origin::Solver, FieldKind::Vector), info("Liquid fraction", Origin::Solver, FieldKind::Scalar)];
        let cx = Context {
            catalog: &catalog,
            surfaces: &[],
            parts: &[],
            centre: [0.0; 3],
            size: 0.1,
            speed: 0.01,
            domain: None,
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        let ps = presets(&cx);
        let (_, make) = ps.iter().find(|(l, _)| l.starts_with("Melt front")).expect("the melt front");
        let Shape::Isosurface { field, value } = make().shape else { panic!() };
        assert_eq!((field.name.as_str(), value), ("Liquid fraction", 0.5));
        assert!(ps.iter().any(|(l, _)| *l == "Section plane coloured by liquid fraction"));
        let plain = [info("Velocity", Origin::Solver, FieldKind::Vector)];
        let cx = Context { catalog: &plain, ..cx };
        assert!(!presets(&cx).iter().any(|(l, _)| l.contains("liquid fraction")));
    }

    #[test]
    fn a_mixing_plane_offers_its_bands() {
        let catalog = [info("Velocity", Origin::Solver, FieldKind::Vector)];
        let cx = Context {
            catalog: &catalog,
            surfaces: &[],
            parts: &[],
            centre: [0.0; 3],
            size: 1.0,
            speed: 5.0,
            domain: None,
            reports: &[],
            ranges: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        assert!(!presets(&cx).iter().any(|(l, _)| l.starts_with("Mixing plane")));
        let catalog = [info("Velocity", Origin::Solver, FieldKind::Vector), info("Mixing plane band", Origin::Solver, FieldKind::Scalar)];
        let cx = Context { catalog: &catalog, ..cx };
        let ps = presets(&cx);
        let (_, make) = ps.iter().find(|(l, _)| l.starts_with("Mixing plane bands")).expect("the bands preset");
        let d = make();
        assert!(matches!(&d.shape, Shape::Threshold { field, min, .. } if field.name == "Mixing plane band" && *min > 0.0 && *min < 1.0), "{:?}", d.shape);
    }

    /// Every row of every displayer ends in sight in the browser as it is when Studio starts,
    /// with everything on that a row can show.
    #[test]
    fn a_narrow_panel_shows_the_whole_of_every_displayer() {
        let mut catalog = vec![info("Velocity", Origin::Solver, FieldKind::Vector), info("Turbulent kinetic energy", Origin::Solver, FieldKind::Scalar)];
        catalog.extend(
            ["Pressure coefficient", "Residence time", "Mixing plane band", "Water fraction", "Mach number", "Schlieren", "Liquid fraction", "Q-criterion"]
                .map(|n| info(n, Origin::Derived, FieldKind::Scalar)),
        );
        catalog.extend(VENTILATION_SECTIONS.iter().map(|v| info(v.0, Origin::Solver, FieldKind::Scalar)));
        let surfaces = ["Car/upper_body".to_string(), "domain/-z".to_string()];
        let planes = [("Plane across the wake".to_string(), "Section plane", true), ("Line through the wake".to_string(), "Line probe", false)];
        for parts in [&[][..], &planes[..]] {
            let cx = Context {
                catalog: &catalog,
                surfaces: &surfaces,
                parts,
                centre: [12.345, -6.789, 1.234],
                size: 4.2,
                speed: 30.0,
                domain: Some(([-10.5; 3], [30.25; 3])),
                ranges: &[],
                reports: &[],
                symmetry: &[(MirrorAxis::Y, false)],
                inlets_inside: None,
            };
            let mut f = FieldScene::default();
            f.show_time_and_step(true);
            f.annotations.push(Annotation::new("Drag {report:Drag force}"));
            f.background = Some([1.0; 3]);
            f.view = View::Custom { eye: [-12.345, 6.789, 3.0], target: [0.0; 3], up: [0.0, 0.0, 1.0] };
            f.clip = vec![ClipPlane::across(0, 12.345, true), ClipPlane { normal: [1.0, 1.0, 0.0], ..ClipPlane::across(1, 0.0, true) }];
            for (_, make) in presets(&cx) {
                f.add_displayer(make());
            }
            let velocity = |scale: ColorScaleSpec| ColorBy::Field { field: FieldRef::component("Velocity", Component::Magnitude), scale };
            let set = ColorScaleSpec {
                range: RangeSpec::Fixed { min: -1234.5, max: 1234.5 },
                levels: 12,
                labels: 5,
                format: NumberFormat::Scientific(2),
                anchor: Some([0.9, 0.5]),
                ..Default::default()
            };
            f.add_displayer(Displayer {
                mirror: Some(Mirror { normal: MirrorAxis::Y, at: 1.5 }),
                line_width: 2.0,
                ..Displayer::new("Every setting", Shape::Surfaces { names: vec![surfaces[0].clone()] }, velocity(set))
            });
            for (k, seeds) in [
                Seeds::Plane { origin: cx.centre, normal: [1.0, 0.0, 0.0], size: 6.3, count: 8 },
                Seeds::Sphere { centre: cx.centre, radius: 1.05, count: 50 },
                Seeds::Surfaces { names: vec![], count: 100 },
            ]
            .into_iter()
            .enumerate()
            {
                let shape = Shape::Streamlines { field: "Velocity".into(), seeds, direction: StreamDirection::Both, max_length: 12.5, step: 0.3, max_steps: 10_000 };
                f.add_displayer(Displayer::new(format!("Streamlines {k}"), shape, velocity(ColorScaleSpec::default())));
            }
            let at = VectorSites::Surfaces { names: vec![] };
            f.add_displayer(Displayer::new(
                "Arrows",
                Shape::Vectors { field: "Velocity".into(), at, scale: 0.007, spacing: 0.25, solid: false, projected: false, uniform: false },
                velocity(ColorScaleSpec::default()),
            ));
            for i in 0..f.displayers.len() {
                let name = f.displayers[i].name.clone();
                let mut editor = SceneEditor::default();
                editor.choose("Scene", i);
                let past = crate::app::past_the_edge(|ui| editor.ui(ui, "Scene", &mut f, &cx, Some(View::Iso)));
                assert!(past.is_empty(), "{name}: {} things are cut off:\n{}", past.len(), past.join("\n"));
            }
        }
    }

    #[test]
    fn looking_at_a_scene_changes_nothing_in_it() {
        // (the colours of the example of a house behind trees: a scene that was only opened had
        // moved the last digit of one, and the case had something to save and to undo)
        let cx = Context {
            catalog: &[],
            surfaces: &[],
            parts: &[],
            centre: [0.0; 3],
            size: 4.2,
            speed: 30.0,
            domain: Some(([-10.5; 3], [30.25; 3])),
            ranges: &[],
            reports: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        let mut f = FieldScene { background: Some([0.32, 0.34, 0.38]), ..Default::default() };
        for rgb in [[0.8, 0.76, 0.68], [0.1, 0.45, 0.16], [0.62, 0.13, 0.94]] {
            f.add_displayer(Displayer::new("Wall", Shape::Surfaces { names: vec![] }, ColorBy::Solid { rgb }));
        }
        f.add_displayer(Displayer::new("Sleigh", Shape::Model { path: "sleigh.stl".into(), placement: Default::default() }, ColorBy::Solid { rgb: [0.7, 0.11, 0.09] }));
        f.annotations.push(Annotation::new("The wind 5 m above the ground"));
        let before = f.clone();
        for i in 0..f.displayers.len() {
            let mut editor = SceneEditor::default();
            editor.choose("Scene", i);
            crate::app::past_the_edge(|ui| editor.ui(ui, "Scene", &mut f, &cx, Some(View::Iso)));
            assert_eq!(f, before, "drawing the panel of {}", before.displayers[i].name);
        }
    }

    #[test]
    fn a_fixed_range_starts_from_what_the_bar_spans_in_the_unit_it_is_read_in() {
        let ranges = [("Temperature".to_string(), 294.2, 331.7)];
        let cx = Context {
            catalog: &[],
            surfaces: &[],
            parts: &[],
            centre: [0.0; 3],
            size: 1.0,
            speed: 12.0,
            domain: None,
            ranges: &ranges,
            reports: &[],
            symmetry: &[],
            inlets_inside: None,
        };
        let (warm, scale) = (FieldRef::new("Temperature"), ColorScaleSpec { unit: "°C".into(), ..Default::default() });
        let shown = read_in("K", &warm, &scale);
        let RangeSpec::Fixed { min, max } = fixed_range(&cx, &warm, &scale, &shown) else { panic!("a fixed range") };
        assert!((shown.of(min) - 21.0).abs() < 1e-9 && (shown.of(max) - 59.0).abs() < 1e-9, "{min} to {max} K");
        // before there is a picture
        let cx = Context { ranges: &[], ..cx };
        assert_eq!(fixed_range(&cx, &warm, &scale, &shown), RangeSpec::Fixed { min: 273.15, max: 373.15 });
        let speed = FieldRef::new("Velocity");
        assert_eq!(fixed_range(&cx, &speed, &scale, &ShownAs::own("m/s")), RangeSpec::Fixed { min: 0.0, max: 12.0 });
        // a unit of another kind, and °C on a log scale, leave the field's own
        assert_eq!(read_in("K", &warm, &ColorScaleSpec { unit: "bar".into(), ..Default::default() }).unit, "K");
        assert_eq!(read_in("K", &warm, &ColorScaleSpec { log: true, ..scale }).unit, "K");
    }
}
