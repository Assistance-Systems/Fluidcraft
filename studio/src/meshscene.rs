//! Mesh scene: look at the cells the solver will compute on.
//!
//! Works on any [`MeshDisplay`], so the lattice of the LBM solver and the polyhedral mesh of
//! the finite-volume solver share the same view:
//! * **Section**: a plane normal to x, y or z, every cut cell drawn with its edges and coloured
//!   by kind, with the true part outline on top. Drag to pan, scroll to zoom, hover for a
//!   read-out of the cell under the cursor.
//! * **Several meshes** can share one scene (the LBM lattice, a finite-volume mesh, an overset
//!   mesh, …): each gets a row in the legend to show or hide it and to draw it filled or as
//!   edges only, so one lies over the other.
//! * **3D**: the mesh's boundary faces (for the lattice, the voxel staircase of the part)
//!   with the domain box and the section plane. Left-drag to orbit, right-drag to pan, scroll to zoom.
//! * **Colour by** the cell type or a quality number of each cell (non-orthogonality, skewness,
//!   volume change, aspect ratio, cell volume), with a colour bar; **Show bad cells** draws the
//!   cells that fail the mesh check solid over a see-through mesh (in 3D the whole cells, the
//!   worst first), as a threshold on a mesh quality in STAR-CCM+ shows them.

mod distribution;
mod pair;

use crate::viewport::{Highlight, Preview, PICK, PREVIEW};
use distribution::Distribution;
use pair::Inspection;
use eframe::egui::{self, Color32, ColorImage, Pos2, Rect, Sense, Shape, Stroke, TextureHandle, TextureOptions, Vec2};
use fluidcraft::meshview::{KindInfo, MeshDisplay, Poly, Polygons, VolumePair};
use fluidcraft_mesh::quality::{self, Metric};
use std::sync::{Arc, OnceLock};

type V3 = [f32; 3];

#[derive(Clone, Copy, PartialEq)]
pub enum Mode {
    Section,
    View3D,
}

/// How a mesh is drawn when several share the scene.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Style {
    /// Cells filled by kind (with their edges when "Cell edges" is on).
    Filled,
    /// Only the cell edges, in the mesh's own colour, so a mesh under it shows through.
    Edges,
}

/// Screen axes of a section normal to `axis`: flow (x) stays horizontal where it can, z up.
pub fn plane_axes(axis: usize) -> (usize, usize) {
    match axis {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    }
}

const AXIS: [&str; 3] = ["X", "Y", "Z"];
/// Above this many visible cells the section's fills come from a baked image.
const MAX_VECTOR: usize = 60_000;
const MAX_TEX: usize = 2048;
/// Cells smaller than this on screen get no edges (they would only be a smear of lines).
const MIN_EDGE_PX: f64 = 3.0;
/// Most cell outlines drawn in one frame.
const MAX_EDGES: usize = 250_000;
/// Most 3D boundary faces drawn with edges.
/// Most dense cells drawn as dark areas in one frame (more are drawn every n-th, darker).
const MAX_DENSE: usize = 300_000;
const MAX_3D_EDGES: usize = 400_000;
/// Edge colours of meshes drawn as edges only, in the order they join the scene.
const WIRE: [[u8; 3]; 5] = [[225, 110, 20], [20, 140, 70], [150, 60, 205], [0, 140, 160], [200, 40, 60]];
/// Opacity of the cells that pass the check while only the bad cells are shown.
const SEE_THROUGH: u8 = 40;
/// Most bad cells drawn whole in 3D (the worst first).
const MAX_BAD_3D: usize = 20_000;

/// A quality number of every cell of a mesh, and its smallest and largest finite value.
struct Shade {
    values: Vec<f64>,
    distribution: OnceLock<Distribution>,
    lo: f64,
    hi: f64,
}

impl Shade {
    fn new(values: Vec<f64>) -> Shade {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &v in values.iter().filter(|v| v.is_finite()) {
            lo = lo.min(v);
            hi = hi.max(v);
        }
        Shade { values, lo, hi, distribution: OnceLock::new() }
    }

    fn value(&self, cell: u32) -> f64 {
        self.values.get(cell as usize).copied().unwrap_or(f64::NAN)
    }
}

/// The colour scale of a quality number over every mesh coloured by it.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Scale {
    metric: Metric,
    lo: f64,
    hi: f64,
    /// Colours spread over the logarithm (sizes and ratios spanning powers of ten).
    log: bool,
}

impl Scale {
    fn of<'a>(metric: Metric, shades: impl Iterator<Item = &'a Shade>) -> Option<Scale> {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for s in shades.filter(|s| s.lo <= s.hi) {
            lo = lo.min(s.lo);
            hi = hi.max(s.hi);
        }
        if lo > hi {
            return None;
        }
        // a range made only by rounding (a block of equal cells) is one value: one colour
        if hi - lo <= 1e-9 * lo.abs().max(hi.abs()) {
            hi = lo;
        }
        let log = !matches!(metric, Metric::NonOrthogonality | Metric::Skewness) && lo > 0.0 && hi > 100.0 * lo;
        Some(Scale { metric, lo, hi, log })
    }

    /// Where `v` lies in the range, 0 to 1 (a flat cell's infinite ratio at the top).
    fn t(&self, v: f64) -> f32 {
        if v.is_nan() {
            return 0.0;
        }
        let (a, b, x) = if self.log { (self.lo.ln(), self.hi.ln(), v.max(self.lo).ln()) } else { (self.lo, self.hi, v) };
        if b > a {
            ((x - a) / (b - a)).clamp(0.0, 1.0) as f32
        } else {
            0.0
        }
    }

    fn colour(&self, v: f64) -> [u8; 3] {
        fluidcraft_post::colormap::rgb(&fluidcraft_case::scene::Colormap::BlueRed, self.t(v))
    }
}

/// How a mesh is painted now: the values of the quality number it is coloured by and its bad
/// cells, when asked for and the mesh has them.
#[derive(Default)]
struct Paint {
    shade: Option<Arc<Shade>>,
    bad: Option<Arc<Bad>>,
}

/// The fill of polygon `p` of layer `l`, and its opacity: the colour of its type (a boundary picked
/// in the tree in the pick colour) or of its cell's quality number; see-through when only the bad
/// cells are shown and its cell is not one of them.
fn fill(l: &Layer, paint: &Paint, scale: Option<&Scale>, p: &Poly) -> ([u8; 3], u8) {
    let k = p.kind as usize;
    let picked = l.kinds[k].color != l.base_colors[k];
    let c = match (&paint.shade, scale) {
        (Some(s), Some(sc)) if !picked => sc.colour(s.value(p.cell)),
        _ => l.kinds[k].color,
    };
    match &paint.bad {
        Some(b) if !b.cells.get(p.cell as usize).copied().unwrap_or(false) => (c, SEE_THROUGH),
        _ => (c, 255),
    }
}

/// The cells of a mesh that fail the check, and the worst of them as whole cells for 3D.
struct Bad {
    cells: Vec<bool>,
    count: usize,
    /// Every face of the worst [`MAX_BAD_3D`] bad cells.
    shapes: Polygons,
    drawn: usize,
}

/// One mesh in the scene.
pub struct Layer {
    /// The mesh's name in the case.
    pub name: String,
    mesh: Arc<dyn MeshDisplay>,
    pub kinds: Vec<KindInfo>,
    pub counts: Vec<usize>,
    /// Legend colours as the mesh gave them; `kinds` holds them with the highlight applied.
    base_colors: Vec<[u8; 3]>,
    /// Kinds switched off in the legend.
    pub hidden: Vec<bool>,
    /// The whole mesh is shown.
    pub shown: bool,
    pub style: Style,
    wire: [u8; 3],
    section: Option<(usize, f64, Polygons)>,
    surface: Option<Polygons>,
    /// The quality number the cells are coloured by, per cell (None: the mesh has none).
    shade: Option<(Metric, Option<Arc<Shade>>)>,
    /// The bad cells by the quality number coloured by (or by the check), when asked for.
    bad: Option<(Option<Metric>, Option<Arc<Bad>>)>,
    /// One neighbour scan per immutable mesh, only if the user asks for the distribution.
    pair: OnceLock<Option<VolumePair>>,
}

impl Layer {
    fn new(name: String, mesh: Arc<dyn MeshDisplay>, slot: usize) -> Layer {
        let kinds = mesh.kinds();
        let counts = mesh.counts();
        let hidden = vec![false; kinds.len()];
        let base_colors = kinds.iter().map(|k| k.color).collect();
        Layer {
            name,
            mesh,
            kinds,
            counts,
            base_colors,
            hidden,
            shown: true,
            style: if slot == 0 { Style::Filled } else { Style::Edges },
            wire: WIRE[slot % WIRE.len()],
            section: None,
            surface: None,
            shade: None,
            bad: None,
            pair: OnceLock::new(),
        }
    }

    /// The values of `metric` for every cell, worked out once.
    fn shade(&mut self, metric: Metric) -> Option<Arc<Shade>> {
        if self.shade.as_ref().is_none_or(|(m, _)| *m != metric) {
            self.shade = Some((metric, self.mesh.cell_values(metric).map(|v| Arc::new(Shade::new(v)))));
        }
        self.shade.as_ref().and_then(|(_, s)| s.clone())
    }

    /// The cells failing the limit of `metric` (the check's bad cells when None), worked out once.
    fn bad(&mut self, metric: Option<Metric>) -> Option<Arc<Bad>> {
        if self.bad.as_ref().is_none_or(|(m, _)| *m != metric) {
            let found = match metric {
                Some(m) => self.shade(m).map(|s| {
                    let cells: Vec<bool> = s.values.iter().map(|&v| m.fails(v)).collect();
                    let worst: Vec<u32> = quality::worst(&s.values, m, MAX_BAD_3D).into_iter().filter(|&c| cells[c]).map(|c| c as u32).collect();
                    (cells, worst)
                }),
                None => self.mesh.bad_cells().map(|cells| {
                    let worst: Vec<u32> = cells.iter().enumerate().filter(|(_, b)| **b).map(|(c, _)| c as u32).take(MAX_BAD_3D).collect();
                    (cells, worst)
                }),
            };
            let bad = found.map(|(cells, worst)| {
                let count = cells.iter().filter(|b| **b).count();
                Arc::new(Bad { shapes: self.mesh.cell_shapes(&worst), drawn: worst.len(), cells, count })
            });
            self.bad = Some((metric, bad));
        }
        self.bad.as_ref().and_then(|(_, b)| b.clone())
    }

    fn quality_ui(&mut self, ui: &mut egui::Ui, metric: Metric) -> Option<Inspection> {
        if !self.shown || self.style != Style::Filled {
            return None;
        }
        let shade = self.shade(metric)?;
        let mut focus = None;
        let label = match metric {
            Metric::VolumeChange => "Histogram and worst volume pair",
            _ => "Quality histogram",
        };
        egui::CollapsingHeader::new(label).id_salt(("quality_histogram", &self.name)).show(ui, |ui| {
            shade.distribution.get_or_init(|| Distribution::new(metric, &shade)).ui(ui);
            if metric == Metric::VolumeChange {
                match *self.pair.get_or_init(|| self.mesh.worst_volume_pair()) {
                    Some(pair) => {
                        ui.horizontal_wrapped(|ui| {
                            let [a, b] = pair.cells;
                            let [small, large] = pair.volumes;
                            ui.label(format!("Largest volume jump  ·  cells {a} and {b}  ·  {:.2}:1", large / small))
                                .on_hover_text("Internal faces joining two cells with positive, finite volumes.");
                            if ui.button("Inspect pair in 3D").clicked() {
                                focus = Some(Inspection::new(self, pair));
                            }
                        });
                    }
                    None => {
                        ui.weak("No internal face joins two cells with valid volumes.");
                    }
                }
            }
        });
        focus
    }

    fn ensure_section(&mut self, axis: usize, pos: f64) -> bool {
        let fresh = matches!(&self.section, Some((a, p, _)) if *a == axis && *p == pos);
        if !fresh {
            self.section = Some((axis, pos, self.mesh.section(axis, pos)));
        }
        !fresh
    }

    fn has_surface_kind(&self, k: usize) -> bool {
        self.surface.as_ref().is_some_and(|s| s.polys.iter().any(|p| p.kind as usize == k))
    }

    pub fn total(&self) -> usize {
        self.counts.iter().sum()
    }
}

pub struct MeshScene {
    pub layers: Vec<Layer>,
    lo: [f64; 3],
    hi: [f64; 3],
    /// The body and the mesh next to it, when it is hardly to be seen in the whole: where the
    /// section starts (Fit shows everything, Fit part this again).
    focus: Option<([f64; 3], [f64; 3])>,
    whole: bool,
    pub mode: Mode,
    pub axis: usize,
    /// Plane position as a fraction of the domain along `axis`.
    pub frac: f64,
    pub edges: bool,
    pub outline: bool,
    /// Part triangles in metres, for the true outline on the section.
    part: Arc<Vec<[V3; 3]>>,
    tex: Option<(TextureHandle, Rect)>,
    tex_dirty: bool,
    // 2D camera: world point at the centre of the view and pixels per metre (None = fit)
    centre: Option<[f64; 2]>,
    ppm: Option<f64>,
    // 3D camera
    yaw: f32,
    pitch: f32,
    zoom: f32,
    /// Screen offset of the 3D view centre (right-drag), in points.
    pan: Vec2,
    hover: Option<String>,
    highlight: Option<Highlight>,
    /// A mesh setting drawn over the cells (m): the selected refinement zone or wake refinement,
    /// cut by the section plane or as its edges in 3D.
    preview: Option<Preview>,
    /// Plane placed through the part once a part outline is known.
    placed: bool,
    /// What the cells are coloured by: their type (None) or a quality number.
    pub colour: Option<Metric>,
    /// Only the bad cells stand out, solid over a see-through mesh: those failing the limit of
    /// the quality number coloured by, else the mesh check's bad cells.
    pub bad_only: bool,
    inspection: Option<Inspection>,
}

/// A mesh offered to the scene: its name, the mesh, and the part in metres (empty when the
/// part is not drawn on it).
pub type LayerSource = (String, Arc<dyn MeshDisplay>, Arc<Vec<[V3; 3]>>);

impl MeshScene {
    pub fn empty() -> MeshScene {
        MeshScene {
            layers: vec![],
            lo: [0.0; 3],
            hi: [1.0; 3],
            focus: None,
            whole: false,
            mode: Mode::Section,
            axis: 2,
            frac: 0.5,
            edges: true,
            outline: true,
            part: Arc::new(vec![]),
            tex: None,
            tex_dirty: true,
            centre: None,
            ppm: None,
            yaw: -0.6,
            pitch: -0.35,
            zoom: 1.0,
            pan: Vec2::ZERO,
            hover: None,
            highlight: None,
            preview: None,
            placed: false,
            colour: None,
            bad_only: false,
            inspection: None,
        }
    }

    /// Show these meshes, in this order (the first is drawn first, under the others). A mesh
    /// already shown keeps its legend and style; the camera stays where it is.
    pub fn set_layers(&mut self, list: Vec<LayerSource>) {
        let same = list.len() == self.layers.len() && list.iter().zip(&self.layers).all(|((n, m, _), l)| *n == l.name && Arc::ptr_eq(m, &l.mesh));
        if same {
            return;
        }
        // Cell IDs in an isolated view belong to the previous meshes.
        self.inspection = None;
        let mut old: Vec<Layer> = std::mem::take(&mut self.layers);
        self.part = Arc::new(vec![]);
        for (slot, (name, mesh, part)) in list.into_iter().enumerate() {
            let layer = match old.iter().position(|l| l.name == name && Arc::ptr_eq(&l.mesh, &mesh)) {
                Some(i) => old.swap_remove(i),
                None => Layer::new(name, mesh, slot),
            };
            if self.part.is_empty() {
                self.part = part;
            }
            self.layers.push(layer);
        }
        // the domain is the union of the meshes'
        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
        for l in &self.layers {
            let (a, b) = l.mesh.bounds();
            for k in 0..3 {
                lo[k] = lo[k].min(a[k]);
                hi[k] = hi[k].max(b[k]);
            }
        }
        if self.layers.is_empty() {
            (lo, hi) = ([0.0; 3], [1.0; 3]);
        }
        self.lo = lo;
        self.hi = hi;
        // start at the body only when it is tiny in every mesh
        let looks: Option<Vec<_>> = self.layers.iter().map(|l| l.mesh.first_look()).collect();
        self.focus = looks.and_then(|v| v.into_iter().reduce(|(a, b), (c, d)| ([0, 1, 2].map(|k| a[k].min(c[k])), [0, 1, 2].map(|k| b[k].max(d[k])))));
        // look through the middle of the part by default
        if !self.placed && !self.part.is_empty() {
            let (mut plo, mut phi) = (f32::MAX, f32::MIN);
            for t in self.part.iter() {
                for p in t {
                    plo = plo.min(p[2]);
                    phi = phi.max(p[2]);
                }
            }
            self.axis = 2;
            self.frac = ((0.5 * (plo + phi) as f64 - lo[2]) / (hi[2] - lo[2]).max(1e-30)).clamp(0.0, 1.0);
            self.placed = true;
        }
        let h = self.highlight.take();
        self.set_highlight(h);
        self.tex_dirty = true;
    }

    /// Draw the cells and faces of a boundary picked in the tree in the pick colour.
    pub fn set_highlight(&mut self, h: Option<Highlight>) {
        if h == self.highlight && h.is_some() {
            return;
        }
        self.highlight = h;
        for l in &mut self.layers {
            for (k, base) in l.kinds.iter_mut().zip(&l.base_colors) {
                k.color = if h.is_some_and(|h| h.matches_kind(&k.name)) { PICK } else { *base };
            }
        }
        self.tex_dirty = true;
    }

    /// Draw `p` (in metres) over the cells: a refinement zone or the wake refinement of the mesh
    /// picked in the tree.
    pub fn set_preview(&mut self, p: Option<Preview>) {
        self.preview = p;
    }

    /// Key facts of the meshes, each mesh's under its name when there are several.
    pub fn describe(&self) -> Vec<(String, String)> {
        if self.layers.len() == 1 {
            return self.layers[0].mesh.describe();
        }
        let mut v = Vec::new();
        for l in &self.layers {
            v.push((format!("— {}", l.name), String::new()));
            v.extend(l.mesh.describe());
        }
        v
    }

    fn plane_pos(&self) -> f64 {
        self.lo[self.axis] + self.frac * (self.hi[self.axis] - self.lo[self.axis])
    }

    /// How each mesh is painted now (by layer), and the colour scale of the quality number the
    /// cells are coloured by.
    fn paints(&mut self) -> (Vec<Paint>, Option<Scale>) {
        let (colour, bad_only) = (self.colour, self.bad_only);
        let paints: Vec<Paint> = self
            .layers
            .iter_mut()
            .map(|l| match l.shown && l.style == Style::Filled {
                true => Paint { shade: colour.and_then(|m| l.shade(m)), bad: if bad_only { l.bad(colour) } else { None } },
                false => Paint::default(),
            })
            .collect();
        let scale = colour.and_then(|m| Scale::of(m, paints.iter().filter_map(|p| p.shade.as_deref())));
        (paints, scale)
    }

    /// What the view says about the bad cells: how many, by which limit, or why there are none
    /// to show.
    fn bad_note(&self, paints: &[Paint]) -> Option<String> {
        if !self.bad_only {
            return None;
        }
        let what = match self.colour {
            Some(m) => format!("{} {}", m.name().to_lowercase(), m.bad_when()),
            None => "a face above 70° non-orthogonality or no volume".to_string(),
        };
        let found: Vec<&Bad> = paints.iter().filter_map(|p| p.bad.as_deref()).collect();
        if found.is_empty() {
            return Some("no quality numbers to judge: a lattice's cells are cubes".into());
        }
        let n: usize = found.iter().map(|b| b.count).sum();
        Some(match n {
            0 => format!("no bad cells ({what})"),
            1 => format!("1 bad cell ({what})"),
            n => format!("{} bad cells ({what})", fmt_count(n)),
        })
    }

    /// The colour bar of the quality number, at the bottom right of the view: its range, and the
    /// check's limit marked when it lies inside.
    fn colour_bar(&self, ui: &egui::Ui, rect: Rect, painter: &egui::Painter, scale: &Scale) {
        let (w, h) = (180.0f32, 10.0f32);
        let bar = Rect::from_min_size(rect.right_bottom() + Vec2::new(-w - 16.0, -h - 30.0), Vec2::new(w, h));
        plate(ui, painter, Rect::from_min_max(bar.min - Vec2::new(8.0, 20.0), bar.max + Vec2::new(8.0, 20.0)));
        let mut mesh = egui::Mesh::default();
        let n = 32;
        for i in 0..n {
            let (a, b) = (i as f32 / n as f32, (i + 1) as f32 / n as f32);
            let r = Rect::from_min_max(egui::pos2(bar.left() + a * w, bar.top()), egui::pos2(bar.left() + b * w, bar.bottom()));
            let c = fluidcraft_post::colormap::rgb(&fluidcraft_case::scene::Colormap::BlueRed, 0.5 * (a + b));
            mesh.add_colored_rect(r, rgb(c));
        }
        painter.add(Shape::mesh(mesh));
        let col = ui.visuals().text_color();
        painter.rect_stroke(bar, 0.0, Stroke::new(1.0, col), egui::StrokeKind::Outside);
        let font = egui::FontId::proportional(11.0);
        let m = scale.metric;
        painter.text(bar.left_bottom() + Vec2::new(0.0, 3.0), egui::Align2::LEFT_TOP, m.text(scale.lo), font.clone(), col);
        painter.text(bar.right_bottom() + Vec2::new(0.0, 3.0), egui::Align2::RIGHT_TOP, m.text(scale.hi), font.clone(), col);
        let title = if scale.log { format!("{} (log scale)", m.name()) } else { m.name().to_string() };
        painter.text(bar.center_top() + Vec2::new(0.0, -3.0), egui::Align2::CENTER_BOTTOM, title, font, col);
        // the limit of the check, where it falls in the range
        let limit = match m {
            Metric::NonOrthogonality => Some(quality::MAX_NON_ORTHOGONALITY),
            Metric::Skewness => Some(quality::MAX_SKEWNESS),
            Metric::VolumeChange => Some(quality::MIN_VOLUME_CHANGE),
            Metric::AspectRatio => Some(quality::MAX_ASPECT_RATIO),
            Metric::CellVolume => None,
        };
        if let Some(v) = limit.filter(|v| *v > scale.lo && *v < scale.hi) {
            let x = bar.left() + scale.t(v) * w;
            painter.line_segment([egui::pos2(x, bar.top() - 3.0), egui::pos2(x, bar.bottom() + 3.0)], Stroke::new(2.0, col));
        }
    }

    fn ensure_sections(&mut self) {
        let (axis, pos) = (self.axis, self.plane_pos());
        for l in self.layers.iter_mut().filter(|l| l.shown) {
            if l.ensure_section(axis, pos) {
                self.tex_dirty = true;
            }
        }
    }

    /// Controls above the view.
    fn controls(&mut self, ui: &mut egui::Ui) {
        let before = (self.axis, self.colour, self.bad_only, self.layers.iter().map(|l| (l.shown, l.style, l.hidden.clone())).collect::<Vec<_>>());
        ui.horizontal_wrapped(|ui| {
            ui.selectable_value(&mut self.mode, Mode::Section, "Section");
            ui.selectable_value(&mut self.mode, Mode::View3D, "3D");
            ui.separator();
            ui.label("Plane across");
            for a in 0..3 {
                if ui.selectable_label(self.axis == a, AXIS[a]).clicked() && self.axis != a {
                    self.axis = a;
                    self.frac = 0.5;
                    self.centre = None;
                    self.ppm = None;
                }
            }
            ui.add(egui::Slider::new(&mut self.frac, 0.0..=1.0).show_value(false));
            // or type where the plane is
            let (lo, hi) = (self.lo[self.axis], self.hi[self.axis]);
            let mut pos = self.plane_pos();
            let step = 0.002 * (hi - lo).abs().max(1e-12);
            let r = ui.add(egui::DragValue::new(&mut pos).range(lo.min(hi)..=lo.max(hi)).speed(step).max_decimals(4).prefix(format!("{} = ", AXIS[self.axis])).suffix(" m"));
            if r.on_hover_text(format!("where the plane cuts the {} axis; type a value or drag", AXIS[self.axis])).changed() && hi != lo {
                self.frac = ((pos - lo) / (hi - lo)).clamp(0.0, 1.0);
            }
            ui.separator();
            ui.checkbox(&mut self.edges, "Cell edges").on_hover_text("Draw the edges of every cell big enough to see (zoom in for the small ones)");
            ui.checkbox(&mut self.outline, "Part outline");
            if ui.button("Fit").on_hover_text("Fit the view (or double-click it)").clicked() {
                self.fit();
            }
            if self.focus.is_some() && self.mode == Mode::Section && ui.button("Fit part").on_hover_text("The part and the cells next to it; Fit shows the whole mesh").clicked() {
                self.fit();
                self.whole = false;
            }
        });
        // what the cells are coloured by, and only the bad ones
        ui.horizontal_wrapped(|ui| {
            let tip = |term: &str, or: &str| fluidcraft_api::glossary::lookup(term).map_or(or.to_string(), fluidcraft_api::glossary::tooltip);
            ui.label("Colour by").on_hover_text(tip("Colour by quality", "What the cells are coloured by"));
            egui::ComboBox::from_id_salt("mesh_colour_by").width(150.0).selected_text(self.colour.map_or("Cell type", |m| m.name())).show_ui(ui, |ui| {
                ui.selectable_value(&mut self.colour, None, "Cell type").on_hover_text("Each cell in the colour of its type, as the legend below shows");
                for m in Metric::ALL {
                    ui.selectable_value(&mut self.colour, Some(m), m.name()).on_hover_text(tip(m.name(), ""));
                }
            });
            let what = match self.colour {
                Some(m) => format!("cells whose {} is {}", m.name().to_lowercase(), m.bad_when()),
                None => "the mesh check's bad cells: a face above 70° non-orthogonality, or no volume".into(),
            };
            ui.checkbox(&mut self.bad_only, "Show bad cells")
                .on_hover_text(format!("Draw only the {what} solid, over the rest of the mesh made see-through; in 3D the whole cells, the worst first. Pick a quality number in Colour by to see the cells that fail its limit."));
        });
        // legend: one row per mesh; click an entry to hide or show that kind
        let several = self.layers.len() > 1;
        for l in &mut self.layers {
            ui.horizontal_wrapped(|ui| {
                if several {
                    ui.checkbox(&mut l.shown, egui::RichText::new(&l.name).strong()).on_hover_text("Show or hide this mesh");
                    egui::ComboBox::from_id_salt(("mesh_style", l.name.as_str()))
                        .width(90.0)
                        .selected_text(match l.style {
                            Style::Filled => "Filled",
                            Style::Edges => "Edges only",
                        })
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut l.style, Style::Filled, "Filled").on_hover_text("cells filled by kind");
                            ui.selectable_value(&mut l.style, Style::Edges, "Edges only").on_hover_text("only the cell edges, so the meshes under it show through");
                        });
                    if l.style == Style::Edges {
                        let (r, _) = ui.allocate_exact_size(egui::vec2(18.0, 12.0), Sense::hover());
                        let c = l.wire;
                        ui.painter().line_segment([r.left_center(), r.right_center()], Stroke::new(2.0, Color32::from_rgb(c[0], c[1], c[2])));
                    }
                    ui.separator();
                }
                if !l.shown {
                    ui.weak(format!("{} cells", fmt_count(l.total())));
                    return;
                }
                for (k, info) in l.kinds.iter().enumerate() {
                    let n = l.counts.get(k).copied().unwrap_or(0);
                    if n == 0 && !l.has_surface_kind(k) {
                        continue;
                    }
                    let (r, _) = ui.allocate_exact_size(egui::vec2(12.0, 12.0), Sense::hover());
                    let c = info.color;
                    let col = if l.hidden[k] { Color32::from_gray(200) } else { Color32::from_rgb(c[0], c[1], c[2]) };
                    ui.painter().rect_filled(r, 2.0, col);
                    let text = if n > 0 { format!("{} ({})", info.name, fmt_count(n)) } else { info.name.clone() };
                    let lab = egui::RichText::new(text);
                    let lab = if l.hidden[k] { lab.weak().strikethrough() } else { lab };
                    let tip = match fluidcraft_api::glossary::lookup(&info.name) {
                        Some(t) => format!("{}\n\nClick to hide or show.", fluidcraft_api::glossary::tooltip(t)),
                        None => "Click to hide or show".into(),
                    };
                    if ui.add(egui::Label::new(lab).sense(Sense::click())).on_hover_text(tip).clicked() {
                        l.hidden[k] = !l.hidden[k];
                    }
                    ui.add_space(8.0);
                }
            });
            if let Some(view) = self.colour.and_then(|metric| l.quality_ui(ui, metric)) {
                self.inspection = Some(view);
            }
        }
        if before != (self.axis, self.colour, self.bad_only, self.layers.iter().map(|l| (l.shown, l.style, l.hidden.clone())).collect::<Vec<_>>()) {
            self.tex_dirty = true;
        }
    }

    fn fit(&mut self) {
        self.whole = true;
        self.centre = None;
        self.ppm = None;
        self.yaw = -0.6;
        self.pitch = -0.35;
        self.zoom = 1.0;
        self.pan = Vec2::ZERO;
    }

    pub fn ui(&mut self, ui: &mut egui::Ui) {
        if let Some(view) = &mut self.inspection {
            if view.ui(ui) {
                self.inspection = None;
            }
            return;
        }
        self.controls(ui);
        ui.separator();
        let hover_h = 18.0;
        let size = ui.available_size() - egui::vec2(0.0, hover_h);
        let (rect, resp) = ui.allocate_exact_size(size.max(egui::vec2(10.0, 10.0)), Sense::click_and_drag());
        let painter = ui.painter_at(rect);
        crate::theme::paint_ground(&painter, rect, ui.visuals());
        if resp.double_clicked() {
            self.fit();
        }
        self.hover = None;
        match self.mode {
            Mode::Section => self.section_view(ui, rect, &resp, &painter),
            Mode::View3D => self.view_3d(ui, rect, &resp, &painter),
        }
        ui.horizontal(|ui| match &self.hover {
            Some(h) => {
                ui.monospace(h);
            }
            None => {
                ui.weak(if self.mode == Mode::Section {
                    "drag to pan, scroll to zoom, double-click to fit, hover a cell for details"
                } else {
                    "left-drag to orbit, right-drag to pan, scroll to zoom, double-click to reset"
                });
            }
        });
    }

    fn section_view(&mut self, ui: &egui::Ui, rect: Rect, resp: &egui::Response, painter: &egui::Painter) {
        self.ensure_sections();
        let (paints, scale) = self.paints();
        let (h, v) = plane_axes(self.axis);
        let (wlo, whi) = ([self.lo[h], self.lo[v]], [self.hi[h], self.hi[v]]);
        // pixels per metre that show the box (lo, hi)
        let fits = |lo: [f64; 2], hi: [f64; 2]| 0.95 * (rect.width() as f64 / (hi[0] - lo[0]).max(1e-30)).min(rect.height() as f64 / (hi[1] - lo[1]).max(1e-30));
        let fit = fits(wlo, whi);
        let (slo, shi) = self.focus.map_or((wlo, whi), |(a, b)| ([a[h], a[v]], [b[h], b[v]]));
        let near = fits(slo, shi);
        let (slo, shi) = if self.whole { (wlo, whi) } else { (slo, shi) };
        let mut ppm = self.ppm.unwrap_or(fits(slo, shi));
        let mut centre = self.centre.unwrap_or([0.5 * (slo[0] + shi[0]), 0.5 * (slo[1] + shi[1])]);
        if resp.dragged() {
            let d = resp.drag_delta();
            centre[0] -= d.x as f64 / ppm;
            centre[1] += d.y as f64 / ppm;
            self.centre = Some(centre);
        }
        if resp.hovered() {
            let s = ui.input(|i| i.smooth_scroll_delta.y);
            if s != 0.0 {
                // zoom about the cursor
                if let Some(m) = resp.hover_pos() {
                    let before = [centre[0] + (m.x - rect.center().x) as f64 / ppm, centre[1] - (m.y - rect.center().y) as f64 / ppm];
                    let new = (ppm * (s as f64 * 0.002).exp()).clamp(fit * 0.2, near * 2000.0);
                    centre = [before[0] - (m.x - rect.center().x) as f64 / new, before[1] + (m.y - rect.center().y) as f64 / new];
                    ppm = new;
                    self.ppm = Some(ppm);
                    self.centre = Some(centre);
                }
            }
        }
        let to_screen = |p: [f64; 2]| -> Pos2 { Pos2::new(rect.center().x + ((p[0] - centre[0]) * ppm) as f32, rect.center().y - ((p[1] - centre[1]) * ppm) as f32) };
        let view_lo = [centre[0] - rect.width() as f64 / 2.0 / ppm, centre[1] - rect.height() as f64 / 2.0 / ppm];
        let view_hi = [centre[0] + rect.width() as f64 / 2.0 / ppm, centre[1] + rect.height() as f64 / 2.0 / ppm];

        // visible polygons of every shown mesh (bounding box against the view), with their
        // size on screen in pixels
        let mut visible: Vec<Vec<(usize, f64)>> = Vec::with_capacity(self.layers.len());
        for l in &self.layers {
            let mut vis = Vec::new();
            if let (true, Some((_, _, sec))) = (l.shown, &l.section) {
                for (i, p) in sec.polys.iter().enumerate() {
                    if l.hidden[p.kind as usize] {
                        continue;
                    }
                    let (a, b) = bbox2(sec.points(p), h, v);
                    if b[0] >= view_lo[0] && a[0] <= view_hi[0] && b[1] >= view_lo[1] && a[1] <= view_hi[1] {
                        vis.push((i, (b[0] - a[0]).max(b[1] - a[1]) * ppm));
                    }
                }
            }
            visible.push(vis);
        }
        let in_view: usize = visible.iter().map(|v| v.len()).sum();
        let vector = in_view <= MAX_VECTOR;

        // fills
        if vector {
            let mut mesh = egui::Mesh::default();
            for ((l, vis), paint) in self.layers.iter().zip(&visible).zip(&paints) {
                let sec = &l.section.as_ref().unwrap_or(&EMPTY).2;
                for &(i, px) in vis {
                    let p = &sec.polys[i];
                    let col = match l.style {
                        Style::Filled => {
                            let (c, a) = fill(l, paint, scale.as_ref(), p);
                            rgba(c, a)
                        }
                        // cells too small for edges still show where the mesh is
                        Style::Edges if px < MIN_EDGE_PX => rgba(l.wire, 70),
                        Style::Edges => continue,
                    };
                    let scr: Vec<Pos2> = sec.points(p).iter().map(|q| to_screen([q[h] as f64, q[v] as f64])).collect();
                    fan(&mut mesh, &scr, col);
                }
            }
            painter.add(Shape::mesh(mesh));
        } else {
            // too many cells on screen for vectors: draw a baked image of the section
            if self.tex_dirty || self.tex.is_none() {
                let (img, world) = bake(&self.layers, &paints, scale.as_ref(), h, v);
                match &mut self.tex {
                    Some((t, w)) => {
                        t.set(img, TextureOptions::NEAREST);
                        *w = world;
                    }
                    None => self.tex = Some((ui.ctx().load_texture("mesh_section", img, TextureOptions::NEAREST), world)),
                }
                self.tex_dirty = false;
            }
            let (t, w) = self.tex.as_ref().unwrap();
            let r = Rect::from_two_pos(to_screen([w.min.x as f64, w.max.y as f64]), to_screen([w.max.x as f64, w.min.y as f64]));
            painter.image(t.id(), r, Rect::from_min_max(Pos2::ZERO, Pos2::new(1.0, 1.0)), Color32::WHITE);
        }

        // edges: every cell big enough to see, filled meshes when "Cell edges" is on, meshes
        // drawn as edges only always
        let edge_col = if ui.visuals().dark_mode { Color32::from_rgba_unmultiplied(10, 12, 18, 190) } else { Color32::from_rgba_unmultiplied(30, 40, 55, 160) };
        let (mut drawn, mut small, mut over) = (0usize, 0usize, 0usize);
        let faint = edge_col.gamma_multiply(0.3);
        let mut lines = egui::Mesh::default();
        // cells too small for edges (or past the cap): drawn as dark areas, darker the smaller
        // they are, so a dense mesh reads as dense and not as no mesh at all
        let mut dense: Vec<(usize, usize, f64, Color32)> = vec![];
        for (li, ((l, vis), paint)) in self.layers.iter().zip(&visible).zip(&paints).enumerate() {
            let (want, col, hw) = match l.style {
                Style::Filled => (self.edges, edge_col, 0.5),
                Style::Edges => (true, rgb(l.wire), 0.7),
            };
            if !want {
                continue;
            }
            let sec = &l.section.as_ref().unwrap_or(&EMPTY).2;
            for &(i, px) in vis {
                // the cells that pass, while only the bad ones are shown: faint
                let col = match &paint.bad {
                    Some(b) if !b.cells.get(sec.polys[i].cell as usize).copied().unwrap_or(false) => faint,
                    _ => col,
                };
                if px < MIN_EDGE_PX {
                    small += 1;
                    dense.push((li, i, px, col));
                    continue;
                }
                if drawn >= MAX_EDGES {
                    over += 1;
                    dense.push((li, i, MIN_EDGE_PX * 0.7, col));
                    continue;
                }
                drawn += 1;
                let scr: Vec<Pos2> = sec.points(&sec.polys[i]).iter().map(|q| to_screen([q[h] as f64, q[v] as f64])).collect();
                for k in 0..scr.len() {
                    edge_quad(&mut lines, scr[k], scr[(k + 1) % scr.len()], hw, col);
                }
                if lines.vertices.len() > 400_000 {
                    painter.add(Shape::mesh(std::mem::take(&mut lines)));
                }
            }
        }
        painter.add(Shape::mesh(lines));
        // the dense cells: every n-th one when there are very many, each darker to match
        let stride = dense.len().div_ceil(MAX_DENSE).max(1);
        let mut dark = egui::Mesh::default();
        for &(li, i, px, col) in dense.iter().step_by(stride) {
            let t = (1.0 - px / MIN_EDGE_PX).clamp(0.0, 1.0);
            let a = (0.25 + 0.55 * t).min(0.95);
            // `stride` cells stand for each one drawn: the same darkness as all of them together
            let a = 1.0 - (1.0 - a).powi(stride as i32);
            let rgba = if self.layers[li].style == Style::Edges {
                Color32::from_rgba_unmultiplied(col.r(), col.g(), col.b(), (a * 255.0) as u8)
            } else {
                Color32::from_rgba_unmultiplied(col.r().min(40), col.g().min(45), col.b().min(60), (a * 255.0) as u8)
            };
            let sec = &self.layers[li].section.as_ref().unwrap_or(&EMPTY).2;
            let scr: Vec<Pos2> = sec.points(&sec.polys[i]).iter().map(|q| to_screen([q[h] as f64, q[v] as f64])).collect();
            fan(&mut dark, &scr, rgba);
            if dark.vertices.len() > 400_000 {
                painter.add(Shape::mesh(std::mem::take(&mut dark)));
            }
        }
        painter.add(Shape::mesh(dark));

        // the true part surface cut by the same plane
        if self.outline {
            let pos = self.plane_pos() as f32;
            let a = self.axis;
            let stroke = Stroke::new(1.5, Color32::from_rgb(200, 30, 60));
            for t in self.part.iter() {
                let d = t.map(|p| p[a] - pos);
                let mut pts = Vec::with_capacity(2);
                for k in 0..3 {
                    let (p, q) = (t[k], t[(k + 1) % 3]);
                    let (dp, dq) = (d[k], d[(k + 1) % 3]);
                    if (dp < 0.0) != (dq < 0.0) {
                        let s = dp / (dp - dq);
                        let x = [0, 1, 2].map(|i| p[i] + s * (q[i] - p[i]));
                        pts.push(to_screen([x[h] as f64, x[v] as f64]));
                    }
                }
                if pts.len() == 2 {
                    painter.line_segment([pts[0], pts[1]], stroke);
                }
            }
        }

        // the picked refinement zone or wake refinement, cut by the same plane
        if let Some(p) = &self.preview {
            let pos = self.plane_pos();
            let a = self.axis;
            let stroke = Stroke::new(2.0, rgb(PREVIEW));
            for t in &p.tris {
                let d = t.map(|q| q[a] - pos);
                let mut pts = Vec::with_capacity(2);
                for k in 0..3 {
                    let (e0, e1) = (t[k], t[(k + 1) % 3]);
                    let (d0, d1) = (d[k], d[(k + 1) % 3]);
                    if (d0 < 0.0) != (d1 < 0.0) {
                        let s = d0 / (d0 - d1);
                        let x = [0, 1, 2].map(|i| e0[i] + s * (e1[i] - e0[i]));
                        pts.push(to_screen([x[h], x[v]]));
                    }
                }
                if pts.len() == 2 {
                    painter.line_segment([pts[0], pts[1]], stroke);
                }
            }
        }

        // hover read-out: the top mesh first
        if let Some(m) = resp.hover_pos() {
            let w = [centre[0] + (m.x - rect.center().x) as f64 / ppm, centre[1] - (m.y - rect.center().y) as f64 / ppm];
            'find: for ((l, vis), paint) in self.layers.iter().zip(&visible).zip(&paints).rev() {
                let sec = &l.section.as_ref().unwrap_or(&EMPTY).2;
                for &(i, _) in vis.iter().rev() {
                    let p = &sec.polys[i];
                    let pts: Vec<[f64; 2]> = sec.points(p).iter().map(|q| [q[h] as f64, q[v] as f64]).collect();
                    if inside_convex(&pts, w) {
                        let mut info = l.mesh.cell_info(p.cell);
                        if let (Some(sh), Some(sc)) = (&paint.shade, &scale) {
                            let (q, x) = (sc.metric, sh.value(p.cell));
                            info += &format!(", {} {}{}", q.name().to_lowercase(), q.text(x), if q.fails(x) { format!(" (bad: {})", q.bad_when()) } else { String::new() });
                        }
                        self.hover = Some(if self.layers.len() > 1 { format!("{}: {info}", l.name) } else { info });
                        let scr: Vec<Pos2> = pts.iter().map(|&q| to_screen(q)).collect();
                        painter.add(Shape::closed_line(scr, Stroke::new(2.0, if ui.visuals().dark_mode { Color32::WHITE } else { Color32::BLACK })));
                        break 'find;
                    }
                }
            }
        }

        // axis labels
        let col = ui.visuals().text_color();
        let o = rect.left_bottom() + Vec2::new(24.0, -24.0);
        plate(ui, painter, Rect::from_min_max(o + Vec2::new(-12.0, -52.0), o + Vec2::new(46.0, 10.0)));
        painter.arrow(o, Vec2::new(28.0, 0.0), Stroke::new(1.5, col));
        painter.arrow(o, Vec2::new(0.0, -28.0), Stroke::new(1.5, col));
        painter.text(o + Vec2::new(34.0, 0.0), egui::Align2::LEFT_CENTER, AXIS[h], egui::FontId::proportional(12.0), col);
        painter.text(o + Vec2::new(0.0, -34.0), egui::Align2::CENTER_BOTTOM, AXIS[v], egui::FontId::proportional(12.0), col);
        let weak = ui.visuals().weak_text_color();
        let mut notes = vec![(format!("{} cells in view", fmt_count(in_view)), weak)];
        notes.extend(edge_note(self.edges || self.layers.iter().any(|l| l.shown && l.style == Style::Edges), small, over).map(|n| (n, weak)));
        notes.extend(self.bad_note(&paints).map(|n| (n, col)));
        write_notes(ui, painter, rect, notes);
        if let Some(sc) = &scale {
            self.colour_bar(ui, rect, painter, sc);
        }
    }

    fn view_3d(&mut self, ui: &egui::Ui, rect: Rect, resp: &egui::Response, painter: &egui::Painter) {
        for l in self.layers.iter_mut().filter(|l| l.shown) {
            if l.surface.is_none() {
                l.surface = Some(l.mesh.surface());
            }
        }
        let (paints, colours) = self.paints();
        crate::viewport::orbit_input(ui, rect, resp, &mut self.yaw, &mut self.pitch, &mut self.zoom, &mut self.pan, (0.2, 200.0));
        // frame on the shown surfaces if there are any, else on the domain
        let (mut lo, mut hi) = ([f32::MAX; 3], [f32::MIN; 3]);
        for l in self.layers.iter().filter(|l| l.shown) {
            let surf = l.surface.as_ref().unwrap();
            for p in &surf.polys {
                if l.hidden[p.kind as usize] {
                    continue;
                }
                for q in surf.points(p) {
                    for a in 0..3 {
                        lo[a] = lo[a].min(q[a]);
                        hi[a] = hi[a].max(q[a]);
                    }
                }
            }
        }
        if lo[0] > hi[0] {
            lo = self.lo.map(|x| x as f32);
            hi = self.hi.map(|x| x as f32);
        }
        let c = [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]));
        let extent = (0..3).map(|a| hi[a] - lo[a]).fold(0.0f32, f32::max).max(1e-30);
        let scale = self.zoom * 0.7 * rect.width().min(rect.height()) / extent;
        let (sy, cy, sp, cp) = (self.yaw.sin(), self.yaw.cos(), self.pitch.sin(), self.pitch.cos());
        let project = |p: V3| -> (Pos2, f32) {
            let q = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
            let x1 = cy * q[0] - sy * q[1];
            let y1 = sy * q[0] + cy * q[1];
            let z2 = cp * q[2] - sp * y1;
            let d = sp * q[2] + cp * y1;
            (rect.center() + self.pan + Vec2::new(x1, -z2) * scale, -d)
        };
        let view = [cp * sy, cp * cy, sp];

        // domain box
        let (dlo, dhi) = (self.lo.map(|x| x as f32), self.hi.map(|x| x as f32));
        let corner = |i: usize, lo: V3, hi: V3| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
        let weak = Stroke::new(1.0, ui.visuals().weak_text_color());
        for i in 0..8usize {
            for b in [1usize, 2, 4] {
                if i & b == 0 {
                    painter.line_segment([project(corner(i, dlo, dhi)).0, project(corner(i | b, dlo, dhi)).0], weak);
                }
            }
        }

        // section plane, behind the surface
        let pos = self.plane_pos() as f32;
        let (h, v) = plane_axes(self.axis);
        let mut quad = Vec::new();
        for (a, b) in [(0, 0), (1, 0), (1, 1), (0, 1)] {
            let mut p = [0f32; 3];
            p[self.axis] = pos;
            p[h] = if a == 0 { dlo[h] } else { dhi[h] };
            p[v] = if b == 0 { dlo[v] } else { dhi[v] };
            quad.push(project(p).0);
        }
        painter.add(Shape::convex_polygon(quad, Color32::from_rgba_unmultiplied(90, 150, 240, 30), Stroke::new(1.5, Color32::from_rgb(90, 150, 240))));

        // surface faces of every shown mesh, and the faces of its bad cells when only those are
        // shown, back to front
        let polys_of = |li: usize, whole: bool| -> &Polygons {
            match (whole, &paints[li].bad) {
                (true, Some(b)) => &b.shapes,
                _ => self.layers[li].surface.as_ref().unwrap_or(&EMPTY.2),
            }
        };
        let mut order: Vec<(f32, usize, bool, usize)> = Vec::new();
        for (li, l) in self.layers.iter().enumerate().filter(|(_, l)| l.shown) {
            for whole in [false, true] {
                if whole && paints[li].bad.is_none() {
                    continue;
                }
                let polys = polys_of(li, whole);
                for (i, p) in polys.polys.iter().enumerate() {
                    if l.hidden[p.kind as usize] {
                        continue;
                    }
                    let pts = polys.points(p);
                    order.push((pts.iter().map(|q| project(*q).1).sum::<f32>() / pts.len() as f32, li, whole, i));
                }
            }
        }
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let edges = self.edges && order.len() <= MAX_3D_EDGES;
        let edge_col = Color32::from_rgba_unmultiplied(20, 25, 35, 170);
        // one mesh, back to front; each face's edges are thin quads right after the face, so
        // nearer faces cover the edges behind them
        // (egui meshes hold at most u32 indices, split well before that)
        for chunk in order.chunks(100_000) {
            let mut mesh = egui::Mesh::default();
            for &(_, li, whole, i) in chunk {
                let l = &self.layers[li];
                let surf = polys_of(li, whole);
                let p = &surf.polys[i];
                let pts = surf.points(p);
                let scr: Vec<Pos2> = pts.iter().map(|q| project(*q).0).collect();
                if l.style == Style::Edges {
                    for k in 0..scr.len() {
                        edge_quad(&mut mesh, scr[k], scr[(k + 1) % scr.len()], 0.7, rgb(l.wire));
                    }
                    continue;
                }
                let e1 = [0, 1, 2].map(|a| pts[1][a] - pts[0][a]);
                let e2 = [0, 1, 2].map(|a| pts[2][a] - pts[0][a]);
                let n = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
                let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt().max(1e-30);
                // head light plus a little light from above, so tops and sides read apart
                let lit = ((n[0] * view[0] + n[1] * view[1] + n[2] * view[2]) / len).abs();
                let k = 0.35 + 0.45 * lit + 0.2 * (n[2] / len).abs();
                let (base, a) = fill(l, &paints[li], colours.as_ref(), p);
                let col = Color32::from_rgba_unmultiplied((base[0] as f32 * k) as u8, (base[1] as f32 * k) as u8, (base[2] as f32 * k) as u8, a);
                fan(&mut mesh, &scr, col);
                // see-through faces get no edges
                if edges && a == 255 {
                    for k in 0..scr.len() {
                        edge_quad(&mut mesh, scr[k], scr[(k + 1) % scr.len()], 0.6, edge_col);
                    }
                }
            }
            painter.add(Shape::mesh(mesh));
        }

        // the picked refinement zone or wake refinement over the faces, as its edges
        if let Some(p) = &self.preview {
            let stroke = Stroke::new(1.5, rgb(PREVIEW));
            for l in &p.lines {
                painter.line_segment(l.map(|q| project(q.map(|x| x as f32)).0), stroke);
            }
        }

        let weak = ui.visuals().weak_text_color();
        let faces = order.iter().filter(|o| !o.2).count();
        let mut notes = vec![(format!("{} boundary faces", fmt_count(faces)), weak)];
        if self.edges && !edges {
            notes.push((format!("edges left out above {} faces: hide some kinds in the legend", fmt_count(MAX_3D_EDGES)), weak));
        }
        if let Some(mut note) = self.bad_note(&paints) {
            let (n, drawn): (usize, usize) = paints.iter().filter_map(|p| p.bad.as_deref()).fold((0, 0), |(n, d), b| (n + b.count, d + b.drawn));
            if drawn < n {
                note += &format!(": the worst {} drawn whole", fmt_count(drawn));
            }
            notes.push((note, ui.visuals().text_color()));
        }
        write_notes(ui, painter, rect, notes);
        if let Some(sc) = &colours {
            self.colour_bar(ui, rect, painter, sc);
        }
        // axis triad
        let o = rect.left_bottom() + Vec2::new(36.0, -36.0);
        plate(ui, painter, Rect::from_center_size(o, Vec2::splat(70.0)));
        for (a, col) in [(0, Color32::from_rgb(230, 80, 80)), (1, Color32::from_rgb(80, 200, 100)), (2, Color32::from_rgb(90, 140, 255))] {
            let mut e = [0.0f32; 3];
            e[a] = 1.0;
            let x1 = cy * e[0] - sy * e[1];
            let y1 = sy * e[0] + cy * e[1];
            let z2 = cp * e[2] - sp * y1;
            let tip = o + Vec2::new(x1, -z2) * 26.0;
            painter.line_segment([o, tip], Stroke::new(2.0, col));
            painter.text(tip, egui::Align2::CENTER_CENTER, AXIS[a], egui::FontId::proportional(12.0), col);
        }
    }
}

static EMPTY: (usize, f64, Polygons) = (0, 0.0, Polygons { verts: Vec::new(), polys: Vec::new() });

fn rgb(c: [u8; 3]) -> Color32 {
    Color32::from_rgb(c[0], c[1], c[2])
}

fn rgba(c: [u8; 3], a: u8) -> Color32 {
    Color32::from_rgba_unmultiplied(c[0], c[1], c[2], a)
}

/// Bounding box of a polygon in plane coordinates `(h, v)`.
fn bbox2(pts: &[[f32; 3]], h: usize, v: usize) -> ([f64; 2], [f64; 2]) {
    let (mut a, mut b) = ([f64::MAX; 2], [f64::MIN; 2]);
    for q in pts {
        let w = [q[h] as f64, q[v] as f64];
        for k in 0..2 {
            a[k] = a[k].min(w[k]);
            b[k] = b[k].max(w[k]);
        }
    }
    (a, b)
}

/// A convex polygon as a triangle fan.
fn fan(mesh: &mut egui::Mesh, scr: &[Pos2], col: Color32) {
    let base = mesh.vertices.len() as u32;
    for s in scr {
        mesh.colored_vertex(*s, col);
    }
    for k in 1..scr.len().saturating_sub(1) as u32 {
        mesh.add_triangle(base, base + k, base + k + 1);
    }
}

/// A plate for words over the mesh, whose cells can be as light as they are.
fn plate(ui: &egui::Ui, painter: &egui::Painter, place: Rect) {
    painter.rect_filled(place, 4.0, ui.visuals().window_fill.gamma_multiply(0.85));
}

/// What the view says of itself, line by line in its top right corner.
fn write_notes(ui: &egui::Ui, painter: &egui::Painter, rect: Rect, notes: Vec<(String, Color32)>) {
    let lines: Vec<_> = notes.into_iter().map(|(t, c)| (painter.layout_no_wrap(t, egui::FontId::proportional(12.0), c), c)).collect();
    let size = lines.iter().fold(Vec2::ZERO, |s, (g, _)| Vec2::new(s.x.max(g.size().x), s.y + g.size().y));
    let mut at = rect.right_top() + Vec2::new(-10.0, 10.0);
    plate(ui, painter, Rect::from_min_size(at - Vec2::new(size.x, 0.0), size).expand(5.0));
    for (g, c) in lines {
        let line = g.size();
        painter.galley(at - Vec2::new(line.x, 0.0), g, c);
        at.y += line.y;
    }
}

/// What the section says about edges it did not draw: `small` cells under [`MIN_EDGE_PX`],
/// `over` cells past [`MAX_EDGES`].
fn edge_note(on: bool, small: usize, over: usize) -> Option<String> {
    if !on {
        return None;
    }
    match (small, over) {
        (0, 0) => None,
        (s, 0) => Some(format!("{} cells too small for edges are drawn as dark areas: zoom in to see them", fmt_count(s))),
        (_, o) => Some(format!("{} cells drawn as dark areas, not edges: zoom in", fmt_count(o + small))),
    }
}

/// A line from `a` to `b` as two triangles, `hw` pixels either side.
fn edge_quad(mesh: &mut egui::Mesh, a: Pos2, b: Pos2, hw: f32, col: Color32) {
    let d = b - a;
    let l = d.length();
    if l < 1e-3 {
        return;
    }
    let n = Vec2::new(-d.y, d.x) * (hw / l);
    let v0 = mesh.vertices.len() as u32;
    for p in [a + n, a - n, b - n, b + n] {
        mesh.colored_vertex(p, col);
    }
    mesh.add_triangle(v0, v0 + 1, v0 + 2);
    mesh.add_triangle(v0, v0 + 2, v0 + 3);
}

fn fmt_count(n: usize) -> String {
    if n >= 1_000_000 {
        format!("{:.2} M", n as f64 / 1e6)
    } else if n >= 10_000 {
        format!("{:.1} k", n as f64 / 1e3)
    } else {
        n.to_string()
    }
}

/// Point in a convex polygon (either winding).
fn inside_convex(pts: &[[f64; 2]], p: [f64; 2]) -> bool {
    let mut sign = 0.0f64;
    for k in 0..pts.len() {
        let (a, b) = (pts[k], pts[(k + 1) % pts.len()]);
        let c = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
        if c != 0.0 {
            if sign != 0.0 && c.signum() != sign {
                return false;
            }
            sign = c.signum();
        }
    }
    true
}

/// Rasterise the sections of the shown meshes into one image (fills only; meshes drawn as
/// edges only leave a faint wash in their colour), returning the image and the world
/// rectangle it covers in plane coordinates `(h, v)`.
fn bake(layers: &[Layer], paints: &[Paint], scale: Option<&Scale>, h: usize, v: usize) -> (ColorImage, Rect) {
    let none = Paint::default();
    let secs: Vec<(&Layer, &Paint, &Polygons)> =
        layers.iter().enumerate().filter(|(_, l)| l.shown).filter_map(|(i, l)| l.section.as_ref().map(|s| (l, paints.get(i).unwrap_or(&none), &s.2))).collect();
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for (_, _, sec) in &secs {
        for q in &sec.verts {
            let w = [q[h] as f64, q[v] as f64];
            for k in 0..2 {
                lo[k] = lo[k].min(w[k]);
                hi[k] = hi[k].max(w[k]);
            }
        }
    }
    if lo[0] > hi[0] {
        return (ColorImage::filled([1, 1], Color32::TRANSPARENT), Rect::from_min_max(Pos2::ZERO, Pos2::new(1e-6, 1e-6)));
    }
    let ext = [(hi[0] - lo[0]).max(1e-30), (hi[1] - lo[1]).max(1e-30)];
    let ppm = MAX_TEX as f64 / ext[0].max(ext[1]);
    let (w, hgt) = (((ext[0] * ppm).ceil() as usize).max(1), ((ext[1] * ppm).ceil() as usize).max(1));
    let mut img = ColorImage::filled([w, hgt], Color32::TRANSPARENT);
    for (l, paint, sec) in secs {
        for p in &sec.polys {
            if l.hidden[p.kind as usize] {
                continue;
            }
            // a wash: laid over what is under it with this opacity
            let (col, wash) = match l.style {
                Style::Filled => match fill(l, paint, scale, p) {
                    (c, 255) => (rgb(c), None),
                    (c, a) => (rgb(c), Some(a as f32 / 255.0)),
                },
                Style::Edges => (rgb(l.wire), Some(0.3)),
            };
            let pts: Vec<[f64; 2]> = sec.points(p).iter().map(|q| [(q[h] as f64 - lo[0]) * ppm, (hi[1] - q[v] as f64) * ppm]).collect();
            let (mut a, mut b) = ([f64::MAX; 2], [f64::MIN; 2]);
            for q in &pts {
                for k in 0..2 {
                    a[k] = a[k].min(q[k]);
                    b[k] = b[k].max(q[k]);
                }
            }
            let (x0, x1) = ((a[0] - 0.5).ceil().max(0.0) as usize, ((b[0] - 0.5).floor() as i64).min(w as i64 - 1));
            let (y0, y1) = ((a[1] - 0.5).ceil().max(0.0) as usize, ((b[1] - 0.5).floor() as i64).min(hgt as i64 - 1));
            if x1 < 0 || y1 < 0 {
                continue;
            }
            for y in y0..=y1 as usize {
                for x in x0..=x1 as usize {
                    if inside_convex(&pts, [x as f64 + 0.5, y as f64 + 0.5]) {
                        let px = &mut img.pixels[y * w + x];
                        *px = match wash {
                            Some(a) => blend(*px, col, a),
                            None => col,
                        };
                    }
                }
            }
        }
    }
    let world = Rect::from_min_max(Pos2::new(lo[0] as f32, lo[1] as f32), Pos2::new((lo[0] + w as f64 / ppm) as f32, (lo[1] + hgt as f64 / ppm) as f32));
    (img, world)
}

/// `top` laid over `under` with opacity `a` (an empty pixel takes `top` at that opacity).
fn blend(under: Color32, top: Color32, a: f32) -> Color32 {
    if under.a() == 0 {
        return Color32::from_rgba_unmultiplied(top.r(), top.g(), top.b(), (a * 255.0) as u8);
    }
    let m = |u: u8, t: u8| (u as f32 * (1.0 - a) + t as f32 * a) as u8;
    Color32::from_rgb(m(under.r(), top.r()), m(under.g(), top.g()), m(under.b(), top.b()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn convex_test_both_windings() {
        let sq = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!(inside_convex(&sq, [0.5, 0.5]));
        assert!(!inside_convex(&sq, [1.5, 0.5]));
        let mut r = sq;
        r.reverse();
        assert!(inside_convex(&r, [0.2, 0.9]));
    }

    fn block(n: usize, lo: f64, hi: f64) -> Arc<dyn MeshDisplay> {
        Arc::new(fluidcraft_mesh::block::BlockMesh::new([n, n, n], [lo; 3], [hi; 3]).build().unwrap())
    }

    /// One frame of the scene, headless: every vertex drawn, and how many have colour `c`.
    fn frame(scene: &mut MeshScene, c: Option<Color32>) -> (usize, usize) {
        let ctx = egui::Context::default();
        let input = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(900.0, 700.0))), ..Default::default() };
        let mut out = ctx.run_ui(input, |ui| scene.ui(ui));
        out.textures_delta.clear();
        let (mut all, mut hit) = (0, 0);
        for cs in &out.shapes {
            if let Shape::Mesh(m) = &cs.shape {
                all += m.vertices.len();
                hit += m.vertices.iter().filter(|v| Some(v.color) == c).count();
            }
        }
        (all, hit)
    }

    #[test]
    fn cell_edges_toggle_changes_the_section() {
        let mut s = MeshScene::empty();
        s.set_layers(vec![("Block".into(), block(12, 0.0, 1.0), Arc::new(vec![]))]);
        s.edges = true;
        let (on, _) = frame(&mut s, None);
        s.edges = false;
        let (off, _) = frame(&mut s, None);
        // 144 cells: four vertices per fill, four quads of four per outline
        assert!(on > off + 144 * 12, "edges on {on}, off {off}");
        // and in 3D
        s.mode = Mode::View3D;
        s.edges = true;
        let (on, _) = frame(&mut s, None);
        s.edges = false;
        let (off, _) = frame(&mut s, None);
        assert!(on > off * 3, "3D edges on {on}, off {off}");
    }

    /// The mesh of a wing section 200 chords across starts at the wing, not at a disc without one;
    /// Fit shows all of it. With another mesh beside it, the view starts with both whole.
    #[test]
    fn the_section_starts_at_a_body_that_is_tiny_in_the_mesh() {
        let mut spec = fluidcraft_mesh::airfoil::AirfoilSpec::new("0012", 1.0);
        (spec.around, spec.radius) = (120, 100.0);
        let wing: Arc<dyn MeshDisplay> = Arc::new(fluidcraft_mesh::gmsh::parse(&fluidcraft_mesh::airfoil::generate(&spec).unwrap().msh, 0.01).unwrap());
        let cells: usize = wing.counts().iter().sum();
        let in_view = |s: &mut MeshScene| {
            let ctx = egui::Context::default();
            let input = egui::RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(900.0, 700.0))), ..Default::default() };
            let mut out = ctx.run_ui(input, |ui| s.ui(ui));
            let said = std::mem::take(&mut out.shapes).iter().find_map(|c| match &c.shape {
                Shape::Text(t) => t.galley.text().strip_suffix(" cells in view").map(str::to_string),
                _ => None,
            });
            out.drop_without_applying_deltas();
            said.expect("how many cells are in view")
        };
        let mut s = MeshScene::empty();
        s.set_layers(vec![("Wing".into(), wing.clone(), Arc::new(vec![]))]);
        let start = in_view(&mut s);
        assert_ne!(start, fmt_count(cells), "all {cells} cells are in view");
        s.fit();
        assert_eq!(in_view(&mut s), fmt_count(cells));
        s.fit();
        s.whole = false;
        assert_eq!(in_view(&mut s), start);
        s.set_layers(vec![("Wing".into(), wing, Arc::new(vec![])), ("Block".into(), block(4, 0.0, 1.0), Arc::new(vec![]))]);
        assert!(s.focus.is_none());
    }

    #[test]
    fn small_cells_do_not_switch_off_the_edges_of_big_ones() {
        // a fine mesh in a corner and a coarse one over the domain: before, the first small
        // cell switched off every edge in the section
        let mut s = MeshScene::empty();
        s.set_layers(vec![
            ("Fine".into(), Arc::new(fluidcraft_mesh::block::BlockMesh::new([120, 120, 2], [0.0; 3], [0.05; 3]).build().unwrap()) as _, Arc::new(vec![])),
            ("Coarse".into(), block(6, 0.0, 1.0), Arc::new(vec![])),
        ]);
        s.layers[1].style = Style::Filled;
        s.frac = 0.01;
        let wire_free = frame(&mut s, None).0;
        s.edges = false;
        let none = frame(&mut s, None).0;
        assert!(wire_free > none + 36 * 12, "with edges {wire_free}, without {none}");
    }

    #[test]
    fn cells_are_coloured_by_quality_and_bad_cells_stand_out() {
        // ten flat cells, 1 m across and 0.1 mm thick: every one fails the aspect ratio limit
        let flat: Arc<dyn MeshDisplay> = Arc::new(fluidcraft_mesh::block::BlockMesh::new([1, 1, 10], [0.0; 3], [1.0, 1.0, 0.001]).build().unwrap());
        let mut s = MeshScene::empty();
        s.set_layers(vec![("Flat".into(), flat, Arc::new(vec![]))]);
        s.colour = Some(Metric::AspectRatio);
        let (paints, scale) = s.paints();
        let sc = scale.expect("a colour scale");
        assert!(sc.lo > 10_000.0 && sc.metric == Metric::AspectRatio && !sc.log, "{sc:?}");
        assert!(paints[0].shade.is_some() && paints[0].bad.is_none());
        // only the bad cells: all ten, solid, and drawn whole in 3D
        s.bad_only = true;
        let (paints, scale) = s.paints();
        let b = paints[0].bad.as_ref().unwrap();
        assert_eq!((b.count, b.drawn, b.shapes.len()), (10, 10, 60));
        let p = Poly { first: 0, len: 4, kind: fluidcraft::meshview::poly_kind::HEX, cell: 3 };
        assert_eq!(fill(&s.layers[0], &paints[0], scale.as_ref(), &p).1, 255);
        assert_eq!(s.bad_note(&paints).unwrap(), "10 bad cells (aspect ratio above 10000)");
        s.mode = Mode::View3D;
        let (all, _) = frame(&mut s, None);
        assert!(all >= 60 * 4, "the whole cells are drawn: {all} vertices");

        // a uniform block: no bad cells by any limit, so the whole mesh is see-through
        let mut s = MeshScene::empty();
        s.set_layers(vec![("Block".into(), block(6, 0.0, 1.0), Arc::new(vec![]))]);
        s.bad_only = true;
        let (paints, scale) = s.paints();
        assert_eq!(paints[0].bad.as_ref().unwrap().count, 0);
        assert_eq!(fill(&s.layers[0], &paints[0], scale.as_ref(), &p).1, SEE_THROUGH);
        assert_eq!(s.bad_note(&paints).unwrap(), "no bad cells (a face above 70° non-orthogonality or no volume)");
        let see_through = frame(&mut s, None).0;
        assert!(see_through > 0);
        // coloured by volume change: every cell has 1, the bottom of the scale
        s.bad_only = false;
        s.colour = Some(Metric::VolumeChange);
        let low = rgb(fluidcraft_post::colormap::rgb(&fluidcraft_case::scene::Colormap::BlueRed, 0.0));
        let (_, hit) = frame(&mut s, Some(low));
        assert!(hit >= 36 * 4, "{hit} vertices in the colour of volume change 1");
    }

    #[test]
    fn isolation_draws_both_cells_and_drops_stale_ids_on_remesh() {
        let mesh = fluidcraft_mesh::block::BlockMesh::new([2, 1, 1], [0.0; 3], [1.0; 3]).grading([160.0, 1.0, 1.0]).build().unwrap();
        let mut s = MeshScene::empty();
        s.set_layers(vec![("Pair".into(), Arc::new(mesh), Arc::new(vec![]))]);
        s.colour = Some(Metric::VolumeChange);
        let layer = &s.layers[0];
        let pair = layer.mesh.worst_volume_pair().unwrap();
        s.inspection = Some(Inspection::new(layer, pair));
        for colour in pair::COLOURS {
            assert!(frame(&mut s, Some(rgb(colour))).1 > 0);
        }
        assert!(s.mode == Mode::Section && s.inspection.is_some());
        s.set_layers(vec![("Pair".into(), block(1, 0.0, 1.0), Arc::new(vec![]))]);
        assert!(s.inspection.is_none() && s.layers[0].mesh.worst_volume_pair().is_none());
    }

    #[test]
    fn the_colour_scale_spreads_sizes_over_their_logarithm() {
        let small = Shade::new(vec![1e-6, 1e-3, f64::NAN]);
        let big = Shade::new(vec![1e-2, f64::INFINITY]);
        let sc = Scale::of(Metric::CellVolume, [&small, &big].into_iter()).unwrap();
        assert_eq!((sc.lo, sc.hi, sc.log), (1e-6, 1e-2, true));
        assert!((sc.t(1e-4) - 0.5).abs() < 1e-6);
        assert_eq!((sc.t(1e-9), sc.t(f64::INFINITY), sc.t(f64::NAN)), (0.0, 1.0, 0.0));
        // angles stay linear; nothing finite, no scale
        let angles = Shade::new(vec![0.0, 80.0]);
        let sc = Scale::of(Metric::NonOrthogonality, [&angles].into_iter()).unwrap();
        assert!(!sc.log && (sc.t(20.0) - 0.25).abs() < 1e-6);
        assert!(Scale::of(Metric::Skewness, [&Shade::new(vec![f64::NAN])].into_iter()).is_none());
    }

    #[test]
    fn several_meshes_share_the_scene() {
        let mut s = MeshScene::empty();
        s.set_layers(vec![("Lattice".into(), block(10, 0.0, 1.0), Arc::new(vec![])), ("FV".into(), block(7, -0.2, 1.2), Arc::new(vec![]))]);
        assert_eq!(s.layers.len(), 2);
        // the domain is the union
        assert_eq!((s.lo[0], s.hi[0]), (-0.2, 1.2));
        // the second mesh is drawn as edges in its own colour over the first
        assert_eq!(s.layers[1].style, Style::Edges);
        let wire = rgb(s.layers[1].wire);
        let (_, hit) = frame(&mut s, Some(wire));
        assert!(hit >= 49 * 16, "{hit} vertices in the FV mesh's colour");
        // hidden, it is gone; the legend state survives a repeat of the same meshes
        s.layers[1].shown = false;
        let (_, hit) = frame(&mut s, Some(wire));
        assert_eq!(hit, 0);
        let again = vec![("Lattice".into(), s.layers[0].mesh.clone(), Arc::new(vec![])), ("FV".into(), s.layers[1].mesh.clone(), Arc::new(vec![]))];
        s.set_layers(again);
        assert!(!s.layers[1].shown);
        assert_eq!(s.describe().iter().filter(|(k, _)| k.starts_with('—')).count(), 2);
    }
}
