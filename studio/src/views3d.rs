// SPDX-License-Identifier: AGPL-3.0-or-later
//! Studio's GPU 3D views, drawn by [`Render3d`]: the geometry scene (the part in its wind
//! tunnel, with what is selected in the tree highlighted: surfaces of the part, sides of the
//! tunnel, derived parts) and the render test (Tools > Render test), a made-up scene that shows
//! what the 3D view draws and how fast. Without a GPU the geometry scene is painted the old way,
//! by [`crate::viewport::Viewport`]. A fluid inside the parts is shown instead of the tunnel
//! ([`crate::insideview`]).

use crate::insideview::InsideView;
use crate::pick::{Highlight, Hit, Outline};
use crate::render3d::Render3d;
use crate::viewport::{Preview, PICK, PREVIEW};
use eframe::egui;
use eframe::egui_wgpu::RenderState;
use fluidcraft::case::Case;
use fluidcraft_api::guard;
use fluidcraft_case::scene::{Colormap, DerivedPart};
use fluidcraft_post::pick::Bvh;
use fluidcraft_post::{Drawing, LineSet, Primitive, Scale, TriSurface};
use std::sync::mpsc::{channel, Receiver};
use std::sync::Arc;

type V3 = [f32; 3];

/// Part triangles as read (STL units).
pub type PartTris = Arc<Vec<[[f64; 3]; 3]>>;

/// The part as the geometry scene shows it: its triangles as read (STL units) and the surface
/// each belongs to.
#[derive(Clone)]
pub struct PartShown {
    pub tris: PartTris,
    /// The surface of each triangle, an index into `surfaces` (empty: all the first).
    pub tri_surface: Arc<Vec<u32>>,
    /// The surfaces: "Hull/deck" for the parts of a case made of parts; for an STL file the
    /// names of its solids ("" for one without a name), whose part is the setup's first.
    pub surfaces: Arc<Vec<String>>,
    /// An STL file: `surfaces` are the names of its solids (see [`PartShown::names`]).
    pub plain: bool,
}

impl PartShown {
    /// The surfaces as the setup names them ("Hull/deck"). The solids of an STL file are the
    /// surfaces of the setup's first part when they are the ones it lists, as the solvers read
    /// them; else the whole file is that part's one surface.
    pub fn names(&self, case: &Case) -> Vec<String> {
        if !self.plain {
            return self.surfaces.to_vec();
        }
        let (part, listed) = case.plain_part().unwrap_or_else(|| ("Part".into(), vec![]));
        let same = listed.len() >= 2 && self.surfaces.len() == listed.len() && self.surfaces.iter().all(|n| !n.is_empty() && listed.contains(n));
        let one = listed.first().map_or("surface", |s| s.as_str());
        self.surfaces.iter().map(|s| format!("{part}/{}", if same { s.as_str() } else { one })).collect()
    }

    /// The surface of triangle `i` (an index into `surfaces`).
    pub fn surface_of(&self, i: usize) -> usize {
        (self.tri_surface.get(i).copied().unwrap_or(0) as usize).min(self.surfaces.len().saturating_sub(1))
    }
}

/// The geometry scene as drawn this frame: its response, and what the mouse is on.
pub struct GeometryView {
    pub resp: egui::Response,
    pub hover: Option<Hit>,
}

/// The GPU views of the Studio window.
pub struct Views3d {
    /// The window's GPU, when eframe draws with wgpu.
    rs: Option<RenderState>,
    geometry: Render3d,
    /// The part the geometry drawing was made from, its box and the tunnel drawn around it
    /// (drawing units).
    part: Option<PartTris>,
    bounds: (V3, V3),
    tunnel: (V3, V3),
    /// The way the fluid goes past the part ([`flow_along`]).
    along: (usize, f32),
    /// The fluid inside the parts, when it is there: drawn in place of the tunnel, whose box is then
    /// the parts'.
    inside: Option<Arc<InsideView>>,
    /// The see-through preview drawn with it (a refinement zone picked in the tree).
    preview: Option<Preview>,
    /// The part's triangles ready to be picked, built once per part on a thread of its own.
    bvh: Option<Arc<Bvh>>,
    making_bvh: Option<Receiver<Bvh>>,
    /// What the mouse was on at a point of the view seen by a camera, kept while neither moves.
    last_hover: Option<([f32; 2], crate::render3d::Camera, Option<Hit>)>,
    /// The derived parts drawn over the geometry scene, then the physics zones (from
    /// `first_zone` on), by name, and what they were made from:
    /// the parts, the tunnel and metres per drawing unit.
    derived: Vec<(String, Outline)>,
    derived_from: Option<(Vec<DerivedPart>, (V3, V3), f64)>,
    first_zone: usize,
    test: Option<RenderTest>,
}

impl Views3d {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Views3d {
        Views3d {
            rs: cc.wgpu_render_state.clone(),
            geometry: Render3d::new(),
            part: None,
            bounds: ([0.0; 3], [0.0; 3]),
            tunnel: ([0.0; 3], [0.0; 3]),
            along: (0, 1.0),
            inside: None,
            preview: None,
            bvh: None,
            making_bvh: None,
            last_hover: None,
            derived: vec![],
            derived_from: None,
            first_zone: 0,
            test: None,
        }
    }

    /// A successful import replaces the part. A rebuild of the same assembly keeps its saved view.
    pub fn replace_part(&mut self) {
        self.geometry.replace_part();
    }

    /// Draw the geometry scene on the GPU, with what `highlight` covers in the pick colour,
    /// `preview` see-through over the part and the case's derived parts and physics zones over it, and find what
    /// the mouse is on; None when there is no GPU (paint it the old way). The tunnel is drawn as
    /// the case's domain says ([`tunnel_box`]) and follows when you change it. A fluid inside the
    /// parts has no tunnel: what is around it is drawn, and picked, in place of the part.
    pub fn geometry(&mut self, ui: &mut egui::Ui, part: &PartShown, highlight: &Highlight, case: &Case, preview: Option<&Preview>) -> Option<GeometryView> {
        let rs = self.rs.clone()?;
        let inside = InsideView::of(case, self.inside.as_ref());
        let shown = inside.as_ref().map_or(part, |f| &f.shown);
        let new_part = !self.part.as_ref().is_some_and(|p| Arc::ptr_eq(p, &shown.tris));
        if new_part {
            self.bounds = part_bounds(&part.tris);
            self.geometry.part_bounds = Some(self.bounds);
        }
        let (tunnel, along) = (tunnel_box(case, self.bounds), flow_along(case));
        let same = match (&inside, &self.inside) {
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            (a, b) => a.is_none() && b.is_none(),
        };
        if new_part || !same || self.preview.as_ref() != preview || (self.tunnel, self.along) != (tunnel, along) {
            let again = self.part.is_some() && new_part;
            self.part = Some(shown.tris.clone());
            (self.tunnel, self.along) = (tunnel, along);
            self.inside = inside.clone();
            self.preview = preview.cloned();
            let mut d = inside.as_ref().map_or_else(|| geometry_drawing(part, tunnel, along), |f| f.drawing(part));
            self.sync_derived(case);
            d.focus = d.focus.map(|f| with_zones(f, self.derived[self.first_zone..].iter().filter_map(|(_, o)| box_round(o))));
            d.primitives.extend(preview.map(preview_primitives).into_iter().flatten());
            self.geometry.set_drawing(Arc::new(d));
            if again {
                // another part: show it, looking the same way
                self.geometry.start();
            }
            if new_part {
                self.make_bvh(ui.ctx(), &shown.tris);
            }
        }
        if let Some(b) = self.making_bvh.as_ref().and_then(|rx| rx.try_recv().ok()) {
            self.bvh = Some(Arc::new(b));
            self.making_bvh = None;
            self.last_hover = None;
        }
        let weak = ui.visuals().weak_text_color();
        let mut names = part.names(case);
        match &inside {
            Some(f) => {
                self.geometry.set_overrides(&f.overrides(highlight, &names));
                names = shown.names(case);
            }
            None => self.geometry.set_overrides(&around_overrides(case, highlight, &names, weak)),
        }
        let resp = self.geometry.show(ui, Some(&rs));
        self.sync_derived(case);
        self.paint_derived(ui, &resp, highlight, weak);
        let busy = resp.dragged() || resp.is_pointer_button_down_on();
        let hover = match resp.hover_pos() {
            Some(p) if !busy || resp.clicked() || resp.secondary_clicked() => self.hover(p, resp.rect, shown, &names, !case.fluid_inside()),
            _ => None,
        };
        Some(GeometryView { resp, hover })
    }

    /// Build the hierarchy that picks the part's triangles, on a thread of its own: a large part
    /// takes a moment, and the view goes on meanwhile.
    fn make_bvh(&mut self, ctx: &egui::Context, tris: &PartTris) {
        let (tx, rx) = channel();
        let (tris, ctx) = (tris.clone(), ctx.clone());
        std::thread::spawn(move || {
            let t: Vec<[V3; 3]> = tris.iter().map(|t| t.map(|p| p.map(|v| v as f32))).collect();
            if guard::caught(|| Bvh::new(&t)).is_ok_and(|b| tx.send(b).is_ok()) {
                ctx.request_repaint();
            }
        });
        self.bvh = None;
        self.making_bvh = Some(rx);
        self.last_hover = None;
    }

    /// What the mouse at `pos` is on, kept while the mouse and the camera stay where they are.
    fn hover(&mut self, pos: egui::Pos2, rect: egui::Rect, part: &PartShown, names: &[String], tunnel: bool) -> Option<Hit> {
        let s = [pos.x - rect.min.x, pos.y - rect.min.y];
        let cam = *self.geometry.camera();
        if let Some((p, c, h)) = &self.last_hover {
            if *p == s && *c == cam {
                return h.clone();
            }
        }
        let h = self.hit_at(s, rect.width(), rect.height(), part, names, tunnel);
        self.last_hover = Some((s, cam, h.clone()));
        h
    }

    /// What is at screen point `s` (points from the view's top-left corner) of the geometry scene
    /// `w` × `h` points: a derived line or point or the edge of a physics zone within a few points
    /// of it, else the nearest surface of the part or of a derived part along the ray from the
    /// eye, else the zone the ray goes through (never in front of a part it holds, as a rotating
    /// frame holds its blades), else the side of the tunnel, when there is one, the ray leaves
    /// through (the wall seen from inside).
    fn hit_at(&self, s: [f32; 2], w: f32, h: f32, part: &PartShown, names: &[String], tunnel: bool) -> Option<Hit> {
        const NEAR: f32 = 6.0;
        let cam = self.geometry.camera();
        let at = |p: V3| cam.project(p, w, h);
        let dist = |a: [f32; 2], b: [f32; 2]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
        for (_, (name, o)) in self.derived.iter().enumerate().filter(|(i, (_, o))| *i >= self.first_zone || o.tris.is_empty()) {
            let line = o.lines.iter().flat_map(|l| l.windows(2)).any(|w| match (at(w[0]), at(w[1])) {
                (Some(a), Some(b)) => segment_distance(s, a, b) < NEAR,
                _ => false,
            });
            if line || o.points.iter().filter_map(|p| at(*p)).any(|q| dist(s, q) < NEAR + 2.0) {
                return Some(Hit::Derived(name.clone()));
            }
        }
        let (o, d) = cam.ray(s, w, h);
        let on_part = self.bvh.as_ref().and_then(|b| b.hit(o, d)).and_then(|x| Some((x.t, Hit::Surface(names.get(part.surface_of(x.tri))?.clone()))));
        let (derived, zones) = self.derived.split_at(self.first_zone.min(self.derived.len()));
        if let Some(h) = first_hit(on_part, derived, o, d).or_else(|| first_hit(None, zones, o, d)) {
            return Some(h);
        }
        let (lo, hi) = self.tunnel;
        crate::pick::exit_side(o, d, lo, hi).filter(|_| tunnel).map(|(k, _)| Hit::Side(k))
    }

    /// Make the shapes of the derived parts and the physics zones again when they, the tunnel or
    /// the case's unit changed.
    fn sync_derived(&mut self, case: &Case) {
        let k = 1.0 / case.tunnel.scale.max(1e-30);
        let parts = fluidcraft_api::scenes::derived_parts(case);
        if self.derived_from.as_ref().is_some_and(|(from, tunnel, kk)| *from == parts && *tunnel == self.tunnel && *kk == k) {
            return;
        }
        let (lo, hi) = self.tunnel;
        let shapes = |p: &[DerivedPart]| p.iter().filter_map(|p| Some((p.name.clone(), crate::pick::derived_shape(&p.shape, k, lo, hi)?))).collect::<Vec<_>>();
        self.derived = shapes(&parts[..case.derived_parts.len()]);
        self.first_zone = self.derived.len();
        self.derived.extend(shapes(&parts[case.derived_parts.len()..]));
        self.derived_from = Some((parts, self.tunnel, k));
        self.last_hover = None;
    }

    /// The derived parts and physics zones over the geometry scene: thin outlines, the highlighted ones filled
    /// see-through and outlined bold in the pick colour.
    fn paint_derived(&self, ui: &egui::Ui, resp: &egui::Response, highlight: &Highlight, weak: egui::Color32) {
        let rect = resp.rect;
        let cam = self.geometry.camera();
        let at = |p: V3| cam.project(p, rect.width(), rect.height()).map(|s| rect.min + egui::vec2(s[0], s[1]));
        let painter = ui.painter_at(rect);
        let pick = egui::Color32::from_rgb(PICK[0], PICK[1], PICK[2]);
        for (name, o) in &self.derived {
            let picked = highlight.derived.contains(name);
            let stroke = if picked { egui::Stroke::new(2.5, pick) } else { egui::Stroke::new(1.0, weak) };
            if picked {
                let fill = egui::Color32::from_rgba_unmultiplied(PICK[0], PICK[1], PICK[2], 60);
                let mut mesh = egui::Mesh::default();
                for t in &o.tris {
                    let Some(q) = t.iter().map(|p| at(*p)).collect::<Option<Vec<_>>>() else { continue };
                    let base = mesh.vertices.len() as u32;
                    for p in q {
                        mesh.colored_vertex(p, fill);
                    }
                    mesh.add_triangle(base, base + 1, base + 2);
                }
                painter.add(egui::Shape::mesh(mesh));
            }
            for l in &o.lines {
                for w in l.windows(2) {
                    if let (Some(a), Some(b)) = (at(w[0]), at(w[1])) {
                        painter.line_segment([a, b], stroke);
                    }
                }
            }
            for p in o.points.iter().filter_map(|p| at(*p)) {
                let r = if picked { 7.0 } else { 5.0 };
                painter.line_segment([p - egui::vec2(r, 0.0), p + egui::vec2(r, 0.0)], stroke);
                painter.line_segment([p - egui::vec2(0.0, r), p + egui::vec2(0.0, r)], stroke);
            }
        }
    }

    /// The render test tab.
    pub fn render_test(&mut self, ui: &mut egui::Ui) {
        let t = self.test.get_or_insert_with(RenderTest::new);
        t.ui(ui, self.rs.as_ref());
    }
}

/// Distance from point `p` to the segment `a`–`b` (on the screen).
fn segment_distance(p: [f32; 2], a: [f32; 2], b: [f32; 2]) -> f32 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 { (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
    ((p[0] - a[0] - t * dx).powi(2) + (p[1] - a[1] - t * dy).powi(2)).sqrt()
}

/// A small label beside the mouse at `pos`, kept inside `rect`: what it is on.
pub fn hover_label(ui: &egui::Ui, rect: egui::Rect, pos: egui::Pos2, text: &str) {
    let painter = ui.painter_at(rect);
    let font = egui::FontId::proportional(13.0);
    let galley = painter.layout_no_wrap(text.to_string(), font, ui.visuals().text_color());
    let size = galley.size() + egui::vec2(10.0, 6.0);
    let mut at = pos + egui::vec2(16.0, 14.0);
    at.x = at.x.min(rect.right() - size.x - 2.0).max(rect.left() + 2.0);
    if at.y + size.y > rect.bottom() - 2.0 {
        at.y = pos.y - size.y - 8.0;
    }
    let frame = egui::Rect::from_min_size(at, size);
    painter.rect(frame, 3.0, ui.visuals().window_fill, ui.visuals().window_stroke, egui::StrokeKind::Inside);
    painter.galley(at + egui::vec2(5.0, 3.0), galley, ui.visuals().text_color());
}

// ---------------------------------------------------------------------------------------------
// The geometry scene

/// Primitives of the geometry drawing, by index: the tunnel's edges, the six sides of the tunnel
/// (−X, +X, −Y, +Y, −Z, +Z) each as a face (`FACES + k`) and as its outline (`RINGS + k`), all
/// its edges bold, the inflow arrow, then the part, one primitive per surface (`SURFACES + s`).
const EDGES: usize = 0;
const FACES: usize = 1;
const RINGS: usize = FACES + 6;
const ALL_EDGES: usize = RINGS + 6;
const ARROW: usize = ALL_EDGES + 1;
const SURFACES: usize = ARROW + 1;

/// The part's colour, as the CPU view paints it.
pub const PART_COLOR: [u8; 3] = [150, 170, 190];
pub const ARROW_COLOR: [u8; 3] = [90, 160, 255];

pub fn rgba(c: [u8; 3], alpha: f32) -> [f32; 4] {
    [c[0] as f32 / 255.0, c[1] as f32 / 255.0, c[2] as f32 / 255.0, alpha]
}

pub fn lines(positions: Vec<[f32; 3]>, strips: Vec<u32>, color: [f32; 4], width: f32) -> Primitive {
    Primitive::Lines(LineSet { positions, strips, values: vec![], scale: None, color, width })
}

/// A primitive for each surface of `part`, in the colour `color` gives it.
pub fn surface_primitives(part: &PartShown, color: impl Fn(usize) -> [f32; 4]) -> Vec<Primitive> {
    let mut counts = vec![0usize; part.surfaces.len().max(1)];
    for i in 0..part.tris.len() {
        counts[part.surface_of(i)] += 1;
    }
    let mut positions: Vec<Vec<[f32; 3]>> = counts.iter().map(|c| Vec::with_capacity(3 * c)).collect();
    for (i, t) in part.tris.iter().enumerate() {
        positions[part.surface_of(i)].extend(t.iter().map(|p| p.map(|v| v as f32)));
    }
    let made = positions.into_iter().enumerate().map(|(s, positions)| {
        let indices = (0..positions.len() as u32).collect();
        Primitive::Triangles(TriSurface { positions, normals: vec![], indices, values: vec![], scale: None, color: color(s) })
    });
    made.collect()
}

/// The box around the part's finite corners (a unit box about the origin when there are none).
fn part_bounds(tris: &[[[f64; 3]; 3]]) -> (V3, V3) {
    let (mut lo, mut hi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
    for p in tris.iter().flatten().map(|p| p.map(|v| v as f32)).filter(|p| p.iter().all(|v| v.is_finite())) {
        for a in 0..3 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    if lo[0] > hi[0] {
        ([-0.5; 3], [0.5; 3])
    } else {
        (lo, hi)
    }
}

/// The domain drawn around a part whose box is `lo`–`hi` (drawing units): the case's first
/// region's domain as its panel shows it ([`Case::shown_domain`]), so the outline has the floor
/// at the part when you ticked "Ground at the part's lowest point", the lengths you set on each
/// side, and while the domain is automatic the solver's own: the lattice's tunnel (2 part sizes
/// towards −X, 5 towards +X, 1.5 to the other sides, a part size being the larger of its sizes
/// along Y and Z) or the finite-volume mesh's. A case without a wind tunnel region gets the
/// lattice's. A fluid inside the parts has none: the part's box.
fn tunnel_box(case: &Case, (lo, hi): (V3, V3)) -> (V3, V3) {
    if case.fluid_inside() {
        return (lo, hi);
    }
    let l = (hi[1] - lo[1]).max(hi[2] - lo[2]).max(1e-30);
    let own = ([lo[0] - 2.0 * l, lo[1] - 1.5 * l, lo[2] - 1.5 * l], [hi[0] + 5.0 * l, hi[1] + 1.5 * l, hi[2] + 1.5 * l]);
    // metres per drawing unit, and the part's box in metres
    let m = case.tunnel.scale;
    let size = [0, 1, 2].map(|a| (hi[a] - lo[a]) as f64 * m);
    let Some(region) = case.setup.regions.get(0).filter(|_| case.is_tunnel_region()) else { return own };
    if !(m.is_finite() && m > 0.0 && fluidcraft_case::setup::part_length(size) > 0.0) {
        return own;
    }
    let e = case.shown_domain(region, Some(size)).metres(size);
    if !e.iter().flatten().all(|v| v.is_finite()) {
        return own;
    }
    let side = |a: usize, s: usize| (e[a][s].max(0.0) / m) as f32;
    ([0, 1, 2].map(|a| lo[a] - side(a, 0)), [0, 1, 2].map(|a| hi[a] + side(a, 1)))
}

/// The way the fluid goes past the part, as an axis and which way along it: a stream comes along +X, and what the part's
/// warmth alone moves rises against gravity.
fn flow_along(case: &Case) -> (usize, f32) {
    let rises = || {
        let region = case.setup.regions.get(0).filter(|_| case.in_still_fluid())?;
        let g = case.setup.physics.by_name(&region.physics)?.gravity?;
        let a = (0..3).max_by(|a, b| g[*a].abs().total_cmp(&g[*b].abs()))?;
        (g[a] != 0.0).then(|| (a, -g[a].signum() as f32))
    };
    rises().unwrap_or((0, 1.0))
}

/// The part in its wind tunnel (`tunnel`, see [`tunnel_box`]), a primitive per surface of the
/// part, with the tunnel faces and edges a highlight shows (hidden until then) and an arrow in
/// front of the part the way the flow goes (`along`, see [`flow_along`]). In a tunnel much larger
/// than they are, a view starts at the two.
pub fn geometry_drawing(part: &PartShown, tunnel: (V3, V3), along: (usize, f32)) -> Drawing {
    let (lo, hi) = part_bounds(&part.tris);
    let longest = |(a, b): (V3, V3)| (0..3).map(|k| b[k] - a[k]).fold(1e-30, f32::max);
    let l = 0.5 * longest((lo, hi));
    let (blo, bhi) = tunnel;
    let corner = |i: usize| [if i & 1 == 0 { blo[0] } else { bhi[0] }, if i & 2 == 0 { blo[1] } else { bhi[1] }, if i & 4 == 0 { blo[2] } else { bhi[2] }];
    // the twelve edges, one polyline each
    let mut edge_points = vec![];
    for i in 0..8usize {
        for b in [1usize, 2, 4] {
            if i & b == 0 {
                edge_points.extend([corner(i), corner(i | b)]);
            }
        }
    }
    let pairs: Vec<u32> = (0..=12).map(|k| 2 * k).collect();
    // faces as corner loops: x = min, x = max, then the four sides
    let face = |c: [usize; 4]| c.map(corner);
    let quads = |faces: &[[usize; 4]]| {
        let positions: Vec<[f32; 3]> = faces.iter().flat_map(|f| face(*f)).collect();
        let indices = (0..faces.len() as u32).flat_map(|k| [4 * k, 4 * k + 1, 4 * k + 2, 4 * k, 4 * k + 2, 4 * k + 3]).collect();
        Primitive::Triangles(TriSurface { positions, normals: vec![], indices, values: vec![], scale: None, color: rgba(PICK, 0.0) })
    };
    let ring = |f: [usize; 4]| {
        let mut p = face(f).to_vec();
        p.push(p[0]);
        p
    };
    // corner loops of the sides: −X, +X, −Y, +Y, −Z, +Z (corner bit a set: the + side of axis a)
    let sides = [[0, 2, 6, 4], [1, 3, 7, 5], [0, 1, 5, 4], [2, 3, 7, 6], [0, 1, 3, 2], [4, 5, 7, 6]];
    // the arrow, with a head that shows from every side; no further off than where the flow comes in
    let (a, way) = along;
    let tip = if way > 0.0 { (lo[a] - 0.3 * l).max(blo[a]) } else { (hi[a] + 0.3 * l).min(bhi[a]) };
    // a point so far before the tip, and off the line to it along the two other axes
    let point = |before: f32, off: [f32; 2]| {
        let mut p = [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]));
        p[a] = tip - way * before;
        p[(a + 1) % 3] += off[0];
        p[(a + 2) % 3] += off[1];
        p
    };
    let (a0, a1) = (point(l, [0.0; 2]), point(0.0, [0.0; 2]));
    let (back, side) = (0.25 * l * 0.866, 0.25 * l * 0.5);
    let mut arrow = vec![a0, a1];
    for off in [[side, 0.0], [-side, 0.0], [0.0, side], [0.0, -side]] {
        arrow.extend([a1, point(back, off)]);
    }
    let mut primitives = vec![lines(edge_points.clone(), pairs.clone(), [0.5, 0.5, 0.5, 1.0], 1.0)];
    primitives.extend(sides.iter().map(|f| quads(&[*f])));
    primitives.extend(sides.iter().map(|f| lines(ring(*f), vec![0, 5], rgba(PICK, 0.0), 2.5)));
    primitives.push(lines(edge_points, pairs, rgba(PICK, 0.0), 2.5));
    primitives.push(lines(arrow, (0..=5).map(|k| 2 * k).collect(), rgba(ARROW_COLOR, 1.0), 2.0));
    debug_assert_eq!(primitives.len(), SURFACES);
    primitives.extend(surface_primitives(part, |_| rgba(PART_COLOR, 1.0)));
    let mut d = Drawing { primitives, ..Default::default() };
    d.fit_bounds();
    let near = union((lo, hi), (a0, a0));
    d.focus = (longest(tunnel) > 3.0 * longest(near)).then_some(near);
    d
}

/// The box round an outline; None for one without a point.
fn box_round(o: &Outline) -> Option<(V3, V3)> {
    let points = || o.tris.iter().flatten().chain(o.lines.iter().flatten()).chain(&o.points);
    points().next()?;
    Some(points().fold(([f32::MAX; 3], [f32::MIN; 3]), |b, p| union(b, (*p, *p))))
}

fn union(a: (V3, V3), b: (V3, V3)) -> (V3, V3) {
    (std::array::from_fn(|k| a.0[k].min(b.0[k])), std::array::from_fn(|k| a.1[k].max(b.1[k])))
}

/// The box `part` that a view starts at, with the physics zones beside it, as the trees before a house. One that would
/// make it over three times as long, as the wood round it, stays out: the part would be small again.
fn with_zones(part: (V3, V3), zones: impl Iterator<Item = (V3, V3)>) -> (V3, V3) {
    let longest = |(a, b): (V3, V3)| (0..3).map(|k| b[k] - a[k]).fold(0.0, f32::max);
    zones.filter(|z| longest(union(part, *z)) < 3.0 * longest(part)).fold(part, union)
}

/// A see-through preview as primitives after the geometry drawing's own: translucent faces and
/// their edges.
fn preview_primitives(p: &Preview) -> Vec<Primitive> {
    let f = |q: &[f64; 3]| q.map(|v| v as f32);
    let positions: Vec<[f32; 3]> = p.tris.iter().flat_map(|t| t.iter().map(f)).collect();
    let indices = (0..positions.len() as u32).collect();
    let faces = Primitive::Triangles(TriSurface { positions, normals: vec![], indices, values: vec![], scale: None, color: rgba(PREVIEW, 0.2) });
    let points: Vec<[f32; 3]> = p.lines.iter().flat_map(|l| l.iter().map(f)).collect();
    let strips = (0..=p.lines.len() as u32).map(|k| 2 * k).collect();
    vec![faces, lines(points, strips, rgba(PREVIEW, 1.0), 1.5)]
}

/// The colours of the geometry scene this frame: tunnel edges in the theme's weak colour, and
/// what `h` covers in the pick colour: sides of the tunnel see-through with bold edges, the
/// domain's edges bold, surfaces of the part (`names`, as the setup names them) solid.
pub fn geometry_overrides(h: &Highlight, names: &[String], weak: egui::Color32) -> Vec<(usize, [f32; 4])> {
    let [r, g, b, a] = weak.to_srgba_unmultiplied();
    let mut o = vec![(EDGES, rgba([r, g, b], a as f32 / 255.0))];
    let (face, bold) = (rgba(PICK, 70.0 / 255.0), rgba(PICK, 1.0));
    if h.domain {
        o.push((ALL_EDGES, bold));
    }
    for k in (0..6).filter(|k| h.side(k / 2, k % 2)) {
        o.extend([(FACES + k, face), (RINGS + k, bold)]);
    }
    o.extend(names.iter().enumerate().filter(|(_, n)| h.takes(n)).map(|(s, _)| (SURFACES + s, bold)));
    o
}

/// The same for the parts of `case` with the fluid around them: no arrow where no wind comes in and nothing tells which way the fluid goes
/// ([`flow_along`]), and the parts alone as long as the fluid is inside them and cannot be made yet.
fn around_overrides(case: &Case, h: &Highlight, names: &[String], weak: egui::Color32) -> Vec<(usize, [f32; 4])> {
    let mut o = geometry_overrides(h, names, weak);
    let hidden = [0.0; 4];
    if case.fluid_inside() {
        o.retain(|(k, _)| *k >= SURFACES);
        o.extend([(EDGES, hidden), (ARROW, hidden)]);
    } else if !wind(case) && !case.in_still_fluid() {
        o.push((ARROW, hidden));
    }
    o
}

/// Whether anything comes into the domain around the parts. In still air there is nothing for an arrow to show.
pub fn wind(case: &Case) -> bool {
    !case.setup.regions.get(0).is_some_and(|r| fluidcraft_api::still_air::nothing_blows(case, r))
}

// ---------------------------------------------------------------------------------------------
// The render test

/// Sphere sizes the render test offers: label, triangles.
const DETAIL: [(&str, usize); 4] = [("10 k", 10_000), ("100 k", 100_000), ("1 M", 1_000_000), ("5 M", 5_000_000)];

/// The render test tab: its view, the sphere size, and a drawing being made.
struct RenderTest {
    view: Render3d,
    detail: usize,
    making: Option<(Receiver<Drawing>, std::time::Instant)>,
    /// Seconds the last drawing took to make.
    made: f64,
    /// Turn the view all the time (to see the frame rate).
    turn: bool,
    /// Smoothed seconds per frame while turning.
    frame: f32,
}

impl RenderTest {
    fn new() -> RenderTest {
        let mut t = RenderTest { view: Render3d::new(), detail: 0, making: None, made: 0.0, turn: false, frame: 0.0 };
        t.make();
        t
    }

    /// Make the drawing for the chosen detail on a background thread.
    fn make(&mut self) {
        let n = DETAIL[self.detail].1;
        let (tx, rx) = channel();
        std::thread::spawn(move || {
            if let Ok(d) = guard::caught(|| test_drawing(n)) {
                let _ = tx.send(d);
            }
        });
        self.making = Some((rx, std::time::Instant::now()));
    }

    fn ui(&mut self, ui: &mut egui::Ui, rs: Option<&RenderState>) {
        if let Some((rx, t0)) = &self.making {
            match rx.try_recv() {
                Ok(d) => {
                    self.made = t0.elapsed().as_secs_f64();
                    self.view.set_drawing(Arc::new(d));
                    self.making = None;
                }
                Err(std::sync::mpsc::TryRecvError::Empty) => ui.ctx().request_repaint_after(std::time::Duration::from_millis(50)),
                Err(_) => self.making = None,
            }
        }
        ui.horizontal(|ui| {
            ui.label("Sphere").on_hover_text("How many triangles the sphere is made of: try 5 M to see whether the view keeps up");
            for (k, (name, _)) in DETAIL.iter().enumerate() {
                if ui.selectable_label(self.detail == k, *name).clicked() && self.detail != k {
                    self.detail = k;
                    self.make();
                }
            }
            ui.separator();
            ui.checkbox(&mut self.turn, "Turn").on_hover_text("Turn the view all the time, to see how many pictures a second it draws");
            if self.making.is_some() {
                ui.spinner();
                ui.weak("making the drawing…");
            } else {
                let sent = self.view.upload_seconds().map(|s| format!(", sent to the graphics card in {s:.2} s")).unwrap_or_default();
                ui.weak(format!("made in {:.2} s{sent}", self.made));
            }
            if self.turn && self.frame > 0.0 {
                ui.weak(format!("{:.0} pictures a second", 1.0 / self.frame));
            }
        });
        if self.turn {
            let dt = ui.input(|i| i.unstable_dt).clamp(1e-4, 0.25);
            self.frame = if self.frame > 0.0 { 0.9 * self.frame + 0.1 * dt } else { dt };
            self.view.camera_mut().yaw += 0.5 * dt;
            ui.ctx().request_repaint();
        } else {
            self.frame = 0.0;
        }
        self.view.show(ui, rs);
    }
}

/// Speed of the made-up flow in the render test, m/s.
const U: f32 = 20.0;

/// x velocity of the render test's flow at `p`: potential flow past a sphere of radius 1 at
/// the origin, with a made-up wake behind it (as wide high up as low down, so the plane shows it).
fn test_velocity(p: [f32; 3]) -> f32 {
    let r2 = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).max(1.0);
    let r = r2.sqrt();
    let u = U * (1.0 + 0.5 / (r2 * r) - 1.5 * p[0] * p[0] / (r2 * r2 * r));
    let wake = if p[0] > 0.0 { 14.0 * (-p[1] * p[1] / 0.5).exp() * (1.0 - (-2.0 * p[0]).exp()) * (-p[0] / 8.0).exp() } else { 0.0 };
    u - wake
}

/// Rows of the render test's sphere for about `triangles` triangles (twice as many columns).
fn sphere_rows(triangles: usize) -> usize {
    ((triangles as f64 / 4.0).sqrt().round() as usize).max(4)
}

/// The render test's drawing: a sphere of about `sphere_triangles` triangles coloured by
/// pressure in ten bands, a plane under it coloured by velocity with holes that have no value,
/// grid lines lying on the plane, two helix lines coloured by velocity, a see-through box and
/// two colour bars.
pub fn test_drawing(sphere_triangles: usize) -> Drawing {
    let pressure =
        Scale { title: "Pressure".into(), unit: "Pa".into(), map: Colormap::BlueRed, min: -300.0, max: 250.0, levels: 10, log: false, reversed: false, labels: 0, hidden: false, ..Default::default() };
    let velocity =
        Scale { title: "Velocity: x".into(), unit: "m/s".into(), map: Colormap::Viridis, min: 0.0, max: 25.0, levels: 0, log: false, reversed: false, labels: 0, hidden: false, ..Default::default() };
    // the sphere: potential-flow pressure, q (1 - 9/4 sin² θ) from the upstream point
    let nv = sphere_rows(sphere_triangles);
    let nu = 2 * nv;
    let q = 0.5 * 1.2 * (U as f64).powi(2);
    let (mut positions, mut normals, mut values) = (vec![], vec![], vec![]);
    for j in 0..=nv {
        let th = std::f32::consts::PI * j as f32 / nv as f32;
        for i in 0..=nu {
            let ph = 2.0 * std::f32::consts::PI * i as f32 / nu as f32;
            let n = [th.cos(), th.sin() * ph.cos(), th.sin() * ph.sin()];
            positions.push(n);
            normals.push(n);
            let sin2 = 1.0 - (n[0] as f64).powi(2);
            values.push(pressure.position(q * (1.0 - 2.25 * sin2)));
        }
    }
    let mut indices = Vec::with_capacity(6 * nu * nv);
    for j in 0..nv as u32 {
        for i in 0..nu as u32 {
            let a = j * (nu as u32 + 1) + i;
            let b = a + nu as u32 + 1;
            indices.extend([a, b, a + 1, a + 1, b, b + 1]);
        }
    }
    let sphere = TriSurface { positions, normals, indices, values, scale: Some(0), color: [1.0; 4] };
    // the plane below, with a round and a square hole
    let (x0, x1, y0, y1, z) = (-3.0f32, 4.0f32, -2.5f32, 2.5f32, -1.5f32);
    let (nx, ny) = (140usize, 100usize);
    let (mut positions, mut values) = (vec![], vec![]);
    for j in 0..=ny {
        for i in 0..=nx {
            let p = [x0 + (x1 - x0) * i as f32 / nx as f32, y0 + (y1 - y0) * j as f32 / ny as f32, z];
            let hole = (p[0] - 2.6).powi(2) + (p[1] - 1.3).powi(2) < 0.35f32.powi(2) || (3.0..=3.6).contains(&p[0]) && (-2.0..=-1.0).contains(&p[1]);
            values.push(if hole { f32::NAN } else { velocity.position(test_velocity(p) as f64) });
            positions.push(p);
        }
    }
    let mut indices = vec![];
    for j in 0..ny as u32 {
        for i in 0..nx as u32 {
            let a = j * (nx as u32 + 1) + i;
            let b = a + nx as u32 + 1;
            indices.extend([a, a + 1, b + 1, a, b + 1, b]);
        }
    }
    let plane = TriSurface { positions, normals: vec![], indices, values, scale: Some(1), color: [1.0; 4] };
    // grid lines lying on the plane, a unit apart
    let mut grid = vec![];
    for k in 0..=7 {
        let x = x0 + k as f32;
        grid.extend([[x, y0, z], [x, y1, z]]);
    }
    for k in 0..=5 {
        let y = y0 + k as f32;
        grid.extend([[x0, y, z], [x1, y, z]]);
    }
    let grid_strips = (0..=grid.len() as u32 / 2).map(|k| 2 * k).collect();
    // two helices around the x axis, coloured by velocity
    let (mut helix, mut helix_values) = (vec![], vec![]);
    for phase in [0.0f32, std::f32::consts::PI] {
        for k in 0..=400 {
            let t = x0 + (x1 - x0) * k as f32 / 400.0;
            let p = [t, 1.4 * (2.0 * t + phase).cos(), 1.4 * (2.0 * t + phase).sin()];
            helix_values.push(velocity.position(test_velocity(p) as f64));
            helix.push(p);
        }
    }
    let helices = LineSet { positions: helix, strips: vec![0, 401, 802], values: helix_values, scale: Some(1), color: [1.0; 4], width: 3.0 };
    // a see-through box just above the plane (faces in the same place flicker in any renderer)
    let (blo, bhi) = ([2.0f32, -0.6, z + 0.02], [3.0f32, 0.6, -0.3]);
    let corners: Vec<[f32; 3]> =
        (0..8).map(|i| [if i & 1 == 0 { blo[0] } else { bhi[0] }, if i & 2 == 0 { blo[1] } else { bhi[1] }, if i & 4 == 0 { blo[2] } else { bhi[2] }]).collect();
    let faces: [[u32; 4]; 6] = [[0, 2, 6, 4], [1, 5, 7, 3], [0, 4, 5, 1], [2, 3, 7, 6], [0, 1, 3, 2], [4, 6, 7, 5]];
    let box_indices = faces.iter().flat_map(|f| [f[0], f[1], f[2], f[0], f[2], f[3]]).collect();
    let see_through = TriSurface { positions: corners, normals: vec![], indices: box_indices, values: vec![], scale: None, color: [0.85, 0.9, 1.0, 0.35] };
    let mut d = Drawing {
        primitives: vec![
            Primitive::Triangles(sphere),
            Primitive::Triangles(plane),
            lines(grid, grid_strips, [0.25, 0.25, 0.25, 1.0], 1.0),
            Primitive::Lines(helices),
            Primitive::Triangles(see_through),
        ],
        scales: vec![pressure, velocity],
        bounds: None,
        notes: vec![
            "Render test: a made-up flow".into(),
            "Sphere: pressure in 10 bands. Plane: velocity; its holes have no value (grey).".into(),
            "Lines coloured by velocity; a see-through box.".into(),
        ],
        ..Default::default()
    };
    d.fit_bounds();
    d
}

/// What the ray from `o` along `d` meets first of `best` (how far away, and what) and `shapes`.
fn first_hit(mut best: Option<(f32, Hit)>, shapes: &[(String, Outline)], o: V3, d: V3) -> Option<Hit> {
    for (name, out) in shapes {
        for t in &out.tris {
            if let Some((t, _, _)) = fluidcraft_post::pick::ray_triangle(o, d, t) {
                if best.as_ref().is_none_or(|b| t < b.0) {
                    best = Some((t, Hit::Derived(name.clone())));
                }
            }
        }
    }
    best.map(|(_, h)| h)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::scene::PartShape;
    use serde_json::json;

    #[test]
    fn a_ray_meets_the_nearest_shape() {
        let ball = |name: &str, x: f64| (name.to_string(), crate::pick::derived_shape(&PartShape::Sphere { centre: [x, 0.0, 0.0], radius: 1.0 }, 1.0, [-9.0; 3], [9.0; 3]).unwrap());
        let shapes = [ball("Far", 5.0), ball("Near", 0.0)];
        let (o, d) = ([-9.0, 0.05, 0.02], [1.0, 0.0, 0.0]);
        let hit = |part: Option<f32>| first_hit(part.map(|t| (t, Hit::Surface("Hull/deck".into()))), &shapes, o, d);
        assert_eq!(hit(None), Some(Hit::Derived("Near".into())));
        assert_eq!(hit(Some(12.0)), Some(Hit::Derived("Near".into())));
        assert_eq!(hit(Some(3.0)), Some(Hit::Surface("Hull/deck".into())));
        assert_eq!(first_hit(None, &shapes, [-9.0, 4.0, 0.0], d), None);
    }

    fn cube() -> PartShown {
        let tris = vec![[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [[1.0, 1.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]], [[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 0.0, 0.0]]];
        PartShown { tris: Arc::new(tris), tri_surface: Arc::new(vec![0, 1, 1]), surfaces: Arc::new(vec!["Box/bottom".into(), "Box/top".into()]), plain: false }
    }

    #[test]
    fn the_geometry_drawing_holds_the_part_and_its_tunnel() {
        let part = cube();
        let tunnel = tunnel_box(&Case::default(), part_bounds(&part.tris));
        let d = geometry_drawing(&part, tunnel, (0, 1.0));
        // a primitive per surface of the part, after the tunnel
        assert_eq!(d.primitives.len(), SURFACES + 2);
        let Primitive::Triangles(bottom) = &d.primitives[SURFACES] else { panic!("the part's first surface") };
        assert_eq!((bottom.positions.len(), bottom.indices.len()), (3, 3));
        let Primitive::Triangles(top) = &d.primitives[SURFACES + 1] else { panic!("the part's second surface") };
        assert_eq!((top.positions.len(), top.indices.len()), (6, 6));
        // the tunnel: 2 sizes upstream, 5 downstream, 1.5 to the sides (size 1)
        let (lo, hi) = d.bounds.unwrap();
        let near = |a: [f32; 3], b: [f32; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-5);
        assert!(near(lo, [-2.0, -1.5, -1.5]) && near(hi, [6.0, 2.5, 2.5]), "{lo:?} {hi:?}");
        // the arrow, half the part's size, stands in front of it, and a view starts at the two
        let Primitive::Lines(arrow) = &d.primitives[ARROW] else { panic!() };
        assert!(near(arrow.positions[0], [-0.65, 0.5, 0.5]) && near(arrow.positions[1], [-0.15, 0.5, 0.5]), "{:?}", arrow.positions);
        let (lo, hi) = d.focus.expect("a part that is small in its tunnel");
        assert!(near(lo, [-0.65, 0.0, 0.0]) && near(hi, [1.0; 3]), "{lo:?} {hi:?}");
        // in a tunnel that starts at the part the arrow comes in from outside; in one little larger all of it is shown
        let small = geometry_drawing(&part, ([0.0; 3], [3.0; 3]), (0, 1.0));
        let Primitive::Lines(arrow) = &small.primitives[ARROW] else { panic!() };
        assert!(near(arrow.positions[1], [0.0, 0.5, 0.5]) && small.focus.is_none(), "{:?} {:?}", arrow.positions, small.focus);
        // what rises stands under the part, or wherever gravity pulls
        for (along, from, to) in [((2, 1.0), [0.5, 0.5, -0.65], [0.5, 0.5, -0.15]), ((1, -1.0), [0.5, 1.65, 0.5], [0.5, 1.15, 0.5])] {
            let d = geometry_drawing(&part, tunnel, along);
            let Primitive::Lines(arrow) = &d.primitives[ARROW] else { panic!() };
            assert!(near(arrow.positions[0], from) && near(arrow.positions[1], to), "{:?}", arrow.positions);
            let (lo, hi) = d.focus.unwrap();
            assert!(near(lo, from.map(|v: f32| v.min(0.0))) && near(hi, from.map(|v: f32| v.max(1.0))), "{lo:?} {hi:?}");
        }
        let Primitive::Lines(edges) = &d.primitives[EDGES] else { panic!() };
        assert_eq!((edges.positions.len(), edges.strips.len()), (24, 13));
        // what a highlight shows is hidden until then
        for k in FACES..ARROW {
            let a = match &d.primitives[k] {
                Primitive::Triangles(t) => t.color[3],
                Primitive::Lines(l) => l.color[3],
            };
            assert_eq!(a, 0.0, "primitive {k}");
        }
        // an STL file read as one surface: one primitive for all of it
        let one = PartShown { tri_surface: Arc::new(vec![]), surfaces: Arc::new(vec![String::new()]), plain: true, ..cube() };
        assert_eq!(geometry_drawing(&one, tunnel_box(&Case::default(), part_bounds(&one.tris)), (0, 1.0)).primitives.len(), SURFACES + 1);
    }

    /// A view of a house starts with the trees before it in it, and leaves out the wood they stand in.
    #[test]
    fn a_view_starts_with_the_zones_beside_the_part() {
        let house = ([0.0, -5.0, 0.0], [10.0, 5.0, 8.0]);
        let tree = |x: f32, y: f32| ([x - 2.0, y - 2.0, 0.0], [x + 2.0, y + 2.0, 9.0]);
        let wood = ([-60.0, -40.0, 0.0], [-10.0, 40.0, 12.0]);
        assert_eq!(with_zones(house, [tree(-10.0, 0.0), wood, tree(-10.0, 8.0)].into_iter()), ([-12.0, -5.0, 0.0], [10.0, 10.0, 9.0]));
        assert_eq!(with_zones(house, std::iter::empty()), house);
        let ring = Outline { lines: vec![vec![[0.0, 1.0, 2.0], [3.0, -1.0, 2.0]]], points: vec![[1.0, 1.0, 5.0]], ..Default::default() };
        assert_eq!((box_round(&ring), box_round(&Outline::default())), (Some(([0.0, -1.0, 2.0], [3.0, 1.0, 5.0])), None));
    }

    /// The arrow shows the wind, so it goes when the air is let stand still, and comes back when that is undone.
    #[test]
    fn still_air_has_no_arrow() {
        let mut s = fluidcraft_api::Session::default();
        let arrow = |s: &fluidcraft_api::Session| !around_overrides(&s.case, &Highlight::default(), &["Bin".into()], egui::Color32::GRAY).contains(&(ARROW, [0.0; 4]));
        fluidcraft_api::execute(&mut s, "parts.add", json!({"name": "Bin", "source": {"type": "box", "size": [1.0, 1.0, 1.0]}})).unwrap();
        assert!(arrow(&s) && wind(&s.case));
        fluidcraft_api::execute(&mut s, "case.still_air", json!({"ground": true})).unwrap();
        assert!(!arrow(&s) && !wind(&s.case));
        // (where its own warmth moves it, it shows that way)
        fluidcraft_api::execute(&mut s, "energy.set", json!({"physics": "Fluid", "energy": {"initial_temperature": 293.15, "buoyancy": true}})).unwrap();
        fluidcraft_api::execute(&mut s, "physics.set", json!({"name": "Fluid", "gravity": [0.0, 0.0, -9.81]})).unwrap();
        assert!(arrow(&s) && !wind(&s.case) && flow_along(&s.case) == (2, 1.0));
        (0..3).for_each(|_| drop(fluidcraft_api::execute(&mut s, "case.undo", json!({})).unwrap()));
        assert!(arrow(&s) && wind(&s.case));
    }

    /// The outline is the domain the case has: its floor at the part when you ground it, the
    /// lengths you set, the finite-volume mesh's own for an automatic domain when that solver
    /// runs, in the part's units.
    #[test]
    fn the_tunnel_follows_the_domain() {
        use fluidcraft_case::setup::{Domain, SetupEdit};
        let part = ([0.0f32; 3], [1.0f32; 3]);
        let near = |a: (V3, V3), lo: V3, hi: V3| (0..3).all(|k| (a.0[k] - lo[k]).abs() < 1e-4 && (a.1[k] - hi[k]).abs() < 1e-4);
        // the lattice's own tunnel: 2 sizes towards −X, 5 towards +X, 1.5 to the other sides
        let mut case = Case::default();
        let t = tunnel_box(&case, part);
        assert!(near(t, [-2.0, -1.5, -1.5], [6.0, 2.5, 2.5]), "{t:?}");
        // the floor at the part's lowest point, the rest the lattice's
        case.ground_parts().unwrap();
        let t = tunnel_box(&case, part);
        assert!(near(t, [-2.0, -1.5, 0.0], [6.0, 2.5, 2.5]), "{t:?}");
        // lengths you set, in part lengths
        let name = case.setup.regions.get(0).unwrap().name.clone();
        let set = |case: &mut Case, domain: Domain| case.setup.apply(SetupEdit::SetRegion { name: name.clone(), physics: None, domain: Some(domain) }).unwrap();
        set(&mut case, Domain::part_lengths([1.0, 2.0, 3.0, 4.0, 0.0, 5.0]));
        let t = tunnel_box(&case, part);
        assert!(near(t, [-1.0, -3.0, 0.0], [3.0, 5.0, 6.0]), "{t:?}");
        // the part in millimetres (a thousand drawing units a part length of 1 m): the same box in them
        case.tunnel.scale = 0.001;
        let t = tunnel_box(&case, ([0.0; 3], [1000.0; 3]));
        assert!(near(t, [-1000.0, -3000.0, 0.0], [3000.0, 5000.0, 6000.0]), "{t:?}");
        case.tunnel.scale = 1.0;
        // the finite-volume mesh's lengths for an automatic domain: 6 part lengths behind the part, and as much
        // to the other sides as a cube needs
        set(&mut case, Domain::automatic());
        case.solver.method = fluidcraft::case::SolverMethod::FvRans { time: fluidcraft::case::TimeScheme::Steady, turbulence: fluidcraft::case::RansModel::KOmegaSst };
        let t = tunnel_box(&case, part);
        assert!(near(t, [-5.5, -3.1, -3.1], [7.0, 4.1, 4.1]), "{t:?}");
        case.ground_parts().unwrap();
        let t = tunnel_box(&case, part);
        assert!(near(t, [-8.0, -4.3, 0.0], [7.0, 5.3, 5.3]), "{t:?}");
        // a part without a size has the lattice's tunnel around it (no lengths to scale)
        let flat = tunnel_box(&case, ([0.0; 3], [0.0; 3]));
        assert!(flat.0.iter().chain(flat.1.iter()).all(|v| v.is_finite()));
    }

    #[test]
    fn highlights_pick_their_faces_edges_and_surfaces() {
        let weak = egui::Color32::from_gray(140);
        let names = ["Box/bottom".to_string(), "Box/top".to_string()];
        let shown = |h: &Highlight| geometry_overrides(h, &names, weak).iter().filter(|(_, c)| c[3] > 0.0).map(|(k, _)| *k).collect::<Vec<_>>();
        let of = |s: &[&str]| Highlight::of_surfaces(&s.iter().map(|x| x.to_string()).collect::<Vec<_>>());
        assert_eq!(shown(&Highlight::default()), vec![EDGES]);
        assert_eq!(shown(&of(&["domain/x-"])), vec![EDGES, FACES, RINGS]);
        assert_eq!(shown(&of(&["domain/x+"])), vec![EDGES, FACES + 1, RINGS + 1]);
        assert_eq!(shown(&of(&["domain/y-", "domain/y+", "domain/z-", "domain/z+"])), vec![EDGES, FACES + 2, RINGS + 2, FACES + 3, RINGS + 3, FACES + 4, RINGS + 4, FACES + 5, RINGS + 5]);
        assert_eq!(shown(&of(&["domain/z+"])), vec![EDGES, FACES + 5, RINGS + 5]);
        // a region: the domain's edges and the surfaces in it
        let region = Highlight { domain: true, ..of(&["Box/top"]) };
        assert_eq!(shown(&region), vec![EDGES, ALL_EDGES, SURFACES + 1]);
        // surfaces of the part, one, the other, or the whole part; and a boundary on a surface
        // and a side
        assert_eq!(shown(&of(&["Box/top"])), vec![EDGES, SURFACES + 1]);
        assert_eq!(shown(&Highlight::part("Box")), vec![EDGES, SURFACES, SURFACES + 1]);
        assert_eq!(shown(&Highlight::part("Other")), vec![EDGES]);
        assert_eq!(shown(&of(&["Box/bottom", "domain/x+"])), vec![EDGES, FACES + 1, RINGS + 1, SURFACES]);
        assert_eq!(geometry_overrides(&Highlight::default(), &names, weak)[0].1, [140.0 / 255.0, 140.0 / 255.0, 140.0 / 255.0, 1.0]);
    }

    #[test]
    fn a_line_is_near_the_mouse_by_its_closest_point() {
        assert!((segment_distance([5.0, 3.0], [0.0, 0.0], [10.0, 0.0]) - 3.0).abs() < 1e-6);
        // beyond an end: the distance to that end
        assert!((segment_distance([13.0, 4.0], [0.0, 0.0], [10.0, 0.0]) - 5.0).abs() < 1e-6);
        // a segment that is a point
        assert!((segment_distance([3.0, 4.0], [0.0, 0.0], [0.0, 0.0]) - 5.0).abs() < 1e-6);
    }

    #[test]
    fn an_stl_files_solids_are_its_parts_surfaces_when_the_setup_lists_them() {
        let mut case = Case::default();
        let part = case.plain_part().unwrap().0;
        let shown = |surfaces: &[&str]| PartShown {
            tris: Arc::new(vec![]),
            tri_surface: Arc::new(vec![]),
            surfaces: Arc::new(surfaces.iter().map(|s| s.to_string()).collect()),
            plain: true,
        };
        // one surface: the whole file, however its solids are named
        let listed = case.plain_part().unwrap().1;
        assert_eq!(shown(&["hull", "deck"]).names(&case), vec![format!("{part}/{}", listed[0]); 2]);
        // the solids the setup lists, each a surface
        case.setup.parts.0[0].surfaces = vec!["deck".into(), "hull".into()];
        assert_eq!(shown(&["hull", "deck"]).names(&case), [format!("{part}/hull"), format!("{part}/deck")]);
        // a solid it does not list: the file is its first surface
        assert_eq!(shown(&["hull", "mast"]).names(&case), [format!("{part}/deck"), format!("{part}/deck")]);
        // a case made of parts names them itself
        let made = PartShown { plain: false, ..shown(&["Wing/upper"]) };
        assert_eq!(made.names(&case), ["Wing/upper"]);
    }

    #[test]
    fn the_render_test_has_everything_it_shows() {
        let d = test_drawing(10_000);
        assert_eq!(d.scales.len(), 2);
        let Primitive::Triangles(sphere) = &d.primitives[0] else { panic!() };
        let n = sphere.indices.len() / 3;
        assert!((9_000..=11_000).contains(&n), "{n} sphere triangles");
        assert!(sphere.values.iter().all(|v| (0.0..=1.0).contains(v)));
        let Primitive::Triangles(plane) = &d.primitives[1] else { panic!() };
        let holes = plane.values.iter().filter(|v| v.is_nan()).count();
        assert!(holes > 20 && holes < plane.values.len() / 10, "{holes} corners without a value");
        let Primitive::Lines(helices) = &d.primitives[3] else { panic!() };
        assert_eq!(helices.strips, vec![0, 401, 802]);
        assert_eq!(helices.positions.len(), 802);
        let Primitive::Triangles(glass) = &d.primitives[4] else { panic!() };
        assert!(glass.color[3] < 1.0);
        // the flow is faster beside the sphere than ahead of it, and slow in the wake
        assert!(test_velocity([0.0, 1.5, 0.0]) > test_velocity([-1.5, 0.0, 0.0]));
        assert!(test_velocity([2.0, 0.0, 0.0]) < 0.7 * U);
        // the biggest choice is the 5 million triangles the view is made for
        let rows = sphere_rows(DETAIL[3].1);
        assert!((4_990_000..=5_010_000).contains(&(4 * rows * rows)));
    }
}
