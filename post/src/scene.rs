// SPDX-License-Identifier: AGPL-3.0-or-later
//! The scene builder: a [`FieldScene`] and a solution become a [`Drawing`] (STAR-CCM+: derived
//! parts shown by displayers in a scene).
//!
//! Each visible displayer becomes primitives: triangles for surfaces, sections, isosurfaces and
//! threshold cells; lines for streamlines, vector arrows and cell edges. A displayer coloured by
//! a field gets one colour [`Scale`]: titled with the field ("Velocity: x"), in the field's unit,
//! with the map, bands, log and reversal of its `ColorScaleSpec`, spanning the whole solution
//! (`Auto`), what the displayer shows (`Visible`) or two numbers (`Fixed`). Each vertex carries
//! its position on that scale. The displayer's opacity goes into every primitive's colour, and
//! the scene's outline adds the edges of each zone's box.
//!
//! Problems never stop the drawing: a missing field or an empty cut adds a plain note to
//! [`Drawing::notes`] and the rest still draws.

use crate::data::{FieldSet, Values, ZoneMesh};
use crate::geom::{Frame, Valued, V3};
use crate::interp::Sampler;
use crate::prim::{Drawing, LineSet, Primitive, Scale, Source, TriSurface};
use crate::surface::BoundaryFace;
use crate::{cellfill, glyph, iso, parts, section, stream, surface, surfstream, threshold, transform};
use fluidcraft_case::motion::Transform;
use fluidcraft_case::scene::{ClipPlane, ColorBy, ColorScaleSpec, DerivedPart, Displayer, FieldRef, FieldScene, Fill, Mirror, PartShape, RangeSpec, Seeds, Shape, VectorSites};
use fluidcraft_case::units::{self, ShownAs};
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::Arc;

/// A part's surface, for lattice zones, which have no boundary faces of their own.
#[derive(Clone, Debug)]
pub struct Geometry {
    pub name: String,
    /// Other names that pick it too: the surfaces of the part, or the name of all the parts.
    pub also: Vec<String>,
    /// The part's triangles in its own frame, corners counter-clockwise seen from outside.
    pub triangles: Arc<Vec<[[f32; 3]; 3]>>,
    /// Places the part in the global frame.
    pub transform: Transform,
}

/// Grey of field-coloured primitives for a renderer that shows no values, and of edges.
const NEUTRAL: [f32; 3] = [0.75, 0.75, 0.78];
const EDGE: [f32; 3] = [0.15, 0.15, 0.18];
const OUTLINE: [f32; 3] = [0.35, 0.35, 0.4];

/// Everything a scene draws: each visible displayer becomes primitives; each displayer coloured
/// by a field gets a [`Scale`]. `values` reads the fields (the solution's own, derived ones and
/// field functions); `geometry` gives the parts' triangles for lattice zones.
pub fn draw(scene: &FieldScene, set: &FieldSet, values: &dyn Values, geometry: &[Geometry]) -> Drawing {
    draw_with(scene, set, values, geometry, Parts::default())
}

/// The case's derived parts, which displayers name where they name boundaries, and the
/// triangles of those read from files (a [`Geometry`] named after the part).
#[derive(Clone, Copy, Debug, Default)]
pub struct Parts<'a> {
    pub defs: &'a [DerivedPart],
    pub meshes: &'a [Geometry],
}

impl<'a> Parts<'a> {
    pub fn get(&self, name: &str) -> Option<&'a DerivedPart> {
        self.defs.iter().find(|p| p.name == name)
    }
}

/// What a derived part became.
/// A displayer's line width, or `auto` when it is left automatic.
fn width(d: &Displayer, auto: f32) -> f32 {
    if d.line_width > 0.0 && d.line_width.is_finite() {
        d.line_width.min(20.0)
    } else {
        auto
    }
}

/// Lines across the triangles of `t` where its scale position crosses k / `n` (k = 1 .. n-1),
/// one two-point strip a crossing, lifted a little off the surface so they draw over it.
pub fn contour_lines(t: &TriSurface, n: u32) -> LineSet {
    let mut out = LineSet { strips: vec![0], ..LineSet::default() };
    if t.values.len() != t.positions.len() || n < 2 {
        return out;
    }
    let sub = |a: [f32; 3], b: [f32; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    for tri in t.indices.as_chunks::<3>().0 {
        let idx = [tri[0] as usize, tri[1] as usize, tri[2] as usize];
        let v = idx.map(|i| t.values[i]);
        if v.iter().any(|x| !x.is_finite()) {
            continue;
        }
        let p = idx.map(|i| t.positions[i]);
        let (lo, hi) = (v[0].min(v[1]).min(v[2]), v[0].max(v[1]).max(v[2]));
        let (e1, e2) = (sub(p[1], p[0]), sub(p[2], p[0]));
        let nrm = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
        let area2 = (nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]).sqrt();
        if area2 <= 0.0 {
            continue;
        }
        // lift by a few per cent of the triangle's size, along its normal
        let lift = 0.03 * area2.sqrt() / area2;
        let up = nrm.map(|c| c * lift);
        for k in 1..n {
            let level = k as f32 / n as f32;
            if level <= lo || level >= hi {
                continue;
            }
            let mut pts = Vec::with_capacity(2);
            for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                let (va, vb) = (v[a], v[b]);
                if (va < level) != (vb < level) {
                    let s = (level - va) / (vb - va);
                    pts.push([0, 1, 2].map(|c| p[a][c] + s * (p[b][c] - p[a][c]) + up[c]));
                }
            }
            if pts.len() == 2 {
                out.positions.extend(pts);
                out.strips.push(out.positions.len() as u32);
            }
        }
    }
    out
}

/// Add the polylines of `o` to `to`.
fn append_lines(to: &mut LineSet, o: LineSet) {
    if o.positions.is_empty() {
        return;
    }
    if to.positions.is_empty() {
        let (color, width) = (to.color, to.width);
        *to = o;
        if width > 0.0 {
            (to.color, to.width) = (color, width);
        }
        return;
    }
    let base = to.positions.len() as u32;
    to.strips.pop();
    to.strips.extend(o.strips.iter().map(|i| i + base));
    to.positions.extend(o.positions);
    if to.values.len() + o.values.len() == to.positions.len() {
        to.values.extend(o.values);
    } else {
        to.values.clear();
    }
}

pub enum Built {
    Surface(Valued<TriSurface>, Option<LineSet>),
    Lines(Valued<LineSet>),
}

/// [`draw`] with the case's derived parts.
pub fn draw_with(scene: &FieldScene, set: &FieldSet, values: &dyn Values, geometry: &[Geometry], parts: Parts) -> Drawing {
    draw_mirrored(scene, set, values, geometry, parts, &[])
}

/// [`draw_with`] with the planes the scene's "Mirror at symmetry boundaries" mirrors in (the
/// setup's symmetry boundaries; used when the scene asks for it), besides each displayer's own
/// mirror. Clip planes ([`FieldScene::clip`]) cut every displayer that is clipped, after the
/// mirror copies are made.
pub fn draw_mirrored(scene: &FieldScene, set: &FieldSet, values: &dyn Values, geometry: &[Geometry], parts: Parts, symmetry: &[Mirror]) -> Drawing {
    let mut b = Builder { set, values, geometry, parts, cells: HashMap::new(), d: Drawing::default() };
    b.d.background = scene.background;
    b.d.lighting = scene.lighting;
    b.d.annotations = scene.annotations.iter().filter(|a| !a.text.trim().is_empty()).cloned().collect();
    let planes = transform::live_planes(&scene.clip);
    for (i, disp) in scene.displayers.iter().enumerate().filter(|x| x.1.visible) {
        let first = b.d.primitives.len();
        b.displayer(disp);
        let mirrors: Vec<Mirror> = disp.mirror.into_iter().chain(symmetry.iter().copied().filter(|_| scene.mirror_at_symmetry)).take(4).collect();
        let clip = if disp.clipped { planes.as_slice() } else { &[] };
        if !mirrors.is_empty() || !clip.is_empty() {
            b.transform(first, disp, &mirrors, clip);
        }
        let n = b.d.primitives.len() - b.d.origins.len();
        b.d.origins.extend(std::iter::repeat_n(Some(i), n));
    }
    if scene.outline {
        b.d.primitives.push(Primitive::Lines(outline(set)));
        b.d.origins.push(None);
    }
    b.d.fit_bounds();
    b.d.focus = first_look(set, b.d.bounds);
    b.d
}

/// Where a view of a drawing that spans `drawn` starts, when the body of its mesh is hardly to be
/// seen in it ([`Drawing::focus`]). None when little more than the body is drawn, or on several
/// zones.
fn first_look(set: &FieldSet, drawn: Option<([f32; 3], [f32; 3])>) -> Option<([f32; 3], [f32; 3])> {
    let ([zone], Some((lo, hi))) = (set.zones.as_slice(), drawn) else { return None };
    let ZoneMesh::Poly(m) = &zone.mesh else { return None };
    let (a, b) = m.first_look()?;
    let (mut c, mut d) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
    for i in 0..8 {
        let p = zone.transform.apply([0, 1, 2].map(|k| if i >> k & 1 == 0 { a[k] } else { b[k] }));
        for k in 0..3 {
            c[k] = c[k].min(p[k] as f32);
            d[k] = d[k].max(p[k] as f32);
        }
    }
    let longest = |a: [f32; 3], b: [f32; 3]| (0..3).map(|k| b[k] - a[k]).fold(0.0, f32::max);
    (longest(lo, hi) > 5.0 * longest(c, d)).then_some((c, d))
}

/// A derived part made and coloured by `field`, with the raw field values at its vertices (or
/// line points): for probes and surface averages. Err with the reason when the field cannot be
/// read or the part cannot be made; notes (an empty part) come back beside it.
pub fn part_values(set: &FieldSet, values: &dyn Values, geometry: &[Geometry], parts: Parts, part: &str, field: &FieldRef) -> Result<(Built, Vec<String>), String> {
    let p = parts.get(part).ok_or_else(|| format!("there is no derived part \"{part}\""))?;
    let mut b = Builder { set, values, geometry, parts, cells: HashMap::new(), d: Drawing::default() };
    let col = b.per_zone(field)?;
    let built = b.build_part(p, Some(col.as_slice()), false).ok_or_else(|| b.d.notes.join("; "))?;
    Ok((built, b.d.notes))
}

/// Streamlines traced once, with the values of several fields along them.
pub struct Traced {
    pub lines: LineSet,
    /// Per field asked for, the value at every point of `lines`.
    pub values: Vec<Vec<f64>>,
    /// Seeds outside the flow and the like.
    pub notes: Vec<String>,
}

/// The paths of a streamline displayer (streamlines, or streamlines along surfaces), traced as
/// the scene traces them, with the values of each of `fields` at every point: for exports, which
/// write many fields along one trace. Err with the reason when the displayer draws no
/// streamlines or its vector field cannot be read; notes (seeds outside the flow) come back
/// beside the lines.
pub fn streamlines(set: &FieldSet, values: &dyn Values, geometry: &[Geometry], parts: Parts, disp: &Displayer, fields: &[FieldRef]) -> Result<Traced, String> {
    let mut b = Builder { set, values, geometry, parts, cells: HashMap::new(), d: Drawing::default() };
    let name = &disp.name;
    enum Paths {
        Volume(Vec<stream::Path>),
        Surface(Vec<surfstream::SurfacePath>),
    }
    let traced = match &disp.shape {
        Shape::Streamlines { field, seeds, direction, max_length, step, max_steps } => {
            let Some(u) = b.vectors(field) else { return Err(b.d.notes.join("; ")) };
            let pts = match seeds {
                Seeds::Surfaces { names, count } => {
                    let (faces, points) = b.faces(names);
                    let mut p = stream::seeds_on_faces(&faces, *count, true);
                    p.extend(points);
                    p
                }
                _ => stream::seed_points(set, seeds, geometry).0,
            };
            let paths = stream::trace_with(set, &u, &pts, *direction, *max_length, stream::Integration::from_settings(*step, *max_steps));
            if paths.is_empty() {
                b.note(format!("None of the seeds of \"{name}\" lie in the flow"));
            }
            Paths::Volume(paths)
        }
        Shape::SurfaceStreamlines { field, on, count, direction, max_length } => {
            let Some(u) = b.vectors(field) else { return Err(b.d.notes.join("; ")) };
            let (faces, _) = b.faces(on);
            Paths::Surface(surfstream::trace(&faces, &u, *count, *direction, *max_length))
        }
        _ => return Err(format!("\"{name}\" draws no streamlines")),
    };
    let lines = |colour: Option<&Sampler<1>>| match &traced {
        Paths::Volume(p) => stream::lines(p, colour),
        Paths::Surface(p) => surfstream::lines(p, colour),
    };
    let mut out = vec![];
    for f in fields {
        let col = b.per_zone(f)?;
        out.push(lines(Some(&Sampler::from_cells(set, &col))).values);
    }
    Ok(Traced { lines: lines(None).prim, values: out, notes: b.d.notes })
}

/// The edges of each zone's box, in the global frame.
pub fn outline(set: &FieldSet) -> LineSet {
    let mut l = Valued::<LineSet>::default();
    for z in &set.zones {
        let f = Frame::new(&z.transform);
        let (a, b) = z.mesh.bounds();
        let c = |k: usize| f.to_global([if k & 1 == 0 { a[0] } else { b[0] }, if k & 2 == 0 { a[1] } else { b[1] }, if k & 4 == 0 { a[2] } else { b[2] }]);
        l.push(&[c(0), c(1), c(3), c(2), c(0)], None);
        l.push(&[c(4), c(5), c(7), c(6), c(4)], None);
        for k in 0..4 {
            l.push(&[c(k), c(k + 4)], None);
        }
    }
    let mut p = l.prim;
    p.color = [OUTLINE[0], OUTLINE[1], OUTLINE[2], 1.0];
    p.width = 1.0;
    p
}

/// Cell values of a field for every zone (None where a zone lacks it).
type PerZone = Rc<Vec<Option<Vec<f64>>>>;

/// The boundaries or parts a surface's triangles belong to: (first triangle, name), in order
/// ([`Source::surfaces`]).
type Names = Vec<(u32, String)>;

/// Smallest finite cell value of a field over every zone.
fn cell_min(v: &PerZone) -> Option<f64> {
    v.iter().flatten().flatten().copied().filter(|x| x.is_finite()).reduce(f64::min)
}

struct Builder<'a> {
    set: &'a FieldSet,
    values: &'a dyn Values,
    geometry: &'a [Geometry],
    parts: Parts<'a>,
    /// Fields already read in this drawing, by label.
    cells: HashMap<String, Result<PerZone, String>>,
    d: Drawing,
}

/// "No field "X" in this solution", or the reason the field cannot be read.
fn field_note(f: &str, err: &str) -> String {
    if err.to_lowercase().contains("no field") || err.contains("not found") {
        format!("No field \"{f}\" in this solution")
    } else {
        let mut c = err.chars();
        c.next().map(|x| x.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default()
    }
}

/// A number for a note: plain, without trailing zeros.
fn num(v: f64) -> String {
    crate::colormap::label(v)
}

impl<'a> Builder<'a> {
    /// Mirror copies and clip planes for the primitives of displayer `disp` made since `first`.
    /// Copies come after the displayer's own primitives; every primitive keeps its place in the
    /// lists that run in step with them.
    fn transform(&mut self, first: usize, disp: &Displayer, mirrors: &[Mirror], clip: &[ClipPlane]) {
        let end = self.d.primitives.len();
        if end == first {
            return;
        }
        let d = &mut self.d;
        d.sources.resize(end, Source::default());
        if d.materials.iter().any(|m| m.is_some()) {
            d.materials.resize(end, None);
        }
        let component = match &disp.color {
            ColorBy::Field { field, .. } => Some(field.component),
            ColorBy::Solid { .. } => None,
        };
        // every copy: the original, then each mirror applied to all there are so far
        type Copy = (Vec<Primitive>, Vec<Source>, Vec<Option<crate::model::Material>>);
        let mut copies: Vec<Copy> =
            vec![(d.primitives[first..end].to_vec(), d.sources[first..end].to_vec(), if d.materials.len() >= end { d.materials[first..end].to_vec() } else { vec![] })];
        for m in mirrors {
            let flip = component.is_some_and(|c| m.flips(c));
            let more: Vec<_> = copies
                .iter()
                .map(|(prims, sources, mats)| {
                    let mut np = Vec::with_capacity(prims.len());
                    let mut ns = Vec::with_capacity(prims.len());
                    for (k, p) in prims.iter().enumerate() {
                        match p {
                            Primitive::Triangles(t) => {
                                let scale = t.scale.and_then(|s| d.scales.get(s));
                                let (r, src) = transform::mirror_triangles(t, sources.get(k), m, flip, scale);
                                np.push(Primitive::Triangles(r));
                                ns.push(src.unwrap_or_default());
                            }
                            Primitive::Lines(l) => {
                                let scale = l.scale.and_then(|s| d.scales.get(s));
                                np.push(Primitive::Lines(transform::mirror_lines(l, m, flip, scale)));
                                ns.push(Source::default());
                            }
                        }
                    }
                    (np, ns, mats.clone())
                })
                .collect();
            copies.extend(more);
        }
        // clip the displayer's own and the copies
        for (prims, sources, _) in copies.iter_mut() {
            sources.resize(prims.len(), Source::default());
            transform::clip_range(prims, sources, clip);
        }
        let mut copies = copies.into_iter();
        let (own, own_sources, own_mats) = copies.next().expect("the original");
        d.primitives.splice(first..end, own);
        d.sources.splice(first..end, own_sources);
        if own_mats.len() == end - first {
            d.materials.splice(first..end, own_mats);
        }
        let keep_mats = d.materials.len() >= end;
        for (prims, sources, mats) in copies {
            d.primitives.extend(prims);
            d.sources.extend(sources);
            if keep_mats {
                d.materials.extend(mats);
            }
        }
        // sources for what follows are filled in step by the code that makes them
        d.sources.resize(d.primitives.len(), Source::default());
    }

    fn note(&mut self, s: String) {
        if !self.d.notes.contains(&s) {
            self.d.notes.push(s);
        }
    }

    /// The cell values of `f` in every zone, read once per drawing.
    fn per_zone(&mut self, f: &FieldRef) -> Result<PerZone, String> {
        let key = format!("{}\u{1f}{:?}", f.name, f.component);
        if let Some(r) = self.cells.get(&key) {
            return r.clone();
        }
        let mut first_err = None;
        let v: Vec<Option<Vec<f64>>> = self
            .set
            .zones
            .iter()
            .enumerate()
            .map(|(zi, z)| match self.values.scalar(zi, f) {
                Ok(v) if v.len() == z.n_cells() => Some(v),
                Ok(v) => {
                    first_err.get_or_insert_with(|| format!("\"{}\" has {} values for the {} cells of {}", f.label(), v.len(), z.n_cells(), z.name));
                    None
                }
                Err(e) => {
                    first_err.get_or_insert(e);
                    None
                }
            })
            .collect();
        let r = if v.iter().any(|x| x.is_some()) { Ok(Rc::new(v)) } else { Err(field_note(&f.name, &first_err.unwrap_or_default())) };
        self.cells.insert(key, r.clone());
        r
    }

    fn vectors(&mut self, name: &str) -> Option<Sampler<3>> {
        match Sampler::vector(self.set, self.values, name) {
            Ok(s) => Some(s),
            Err(e) => {
                self.note(field_note(name, &e));
                None
            }
        }
    }

    /// Names split into boundaries (walls, patches, parts) and the case's derived parts.
    fn split<'n>(&self, names: &'n [String]) -> (Vec<String>, Vec<&'a DerivedPart>) {
        let mut walls = vec![];
        let mut derived = vec![];
        for n in names {
            match self.parts.get(n) {
                Some(p) => derived.push(p),
                None => walls.push(n.clone()),
            }
        }
        (walls, derived)
    }

    /// The faces of the named surfaces (walls just off the wall, derived parts on themselves;
    /// none named: every wall) and the points of named lines and points, for seeds and arrows.
    fn faces(&mut self, names: &[String]) -> (Vec<BoundaryFace>, Vec<V3>) {
        let (walls, derived) = self.split(names);
        let mut faces = vec![];
        if names.is_empty() || !walls.is_empty() {
            let (f, missing) = surface::boundary_faces(self.set, &walls, self.geometry);
            for m in &missing {
                self.note(format!("No surface \"{m}\" in this solution"));
            }
            faces = f;
        }
        let mut points = vec![];
        for p in derived {
            match p.shape {
                PartShape::Line { from, to, points: n } => points.extend(parts::line_points(from, to, n)),
                PartShape::Point { at } => points.push(at),
                _ => {
                    if let Some(Built::Surface(t, _)) = self.build_part(p, None, false) {
                        faces.extend(parts::faces_of(&t.prim));
                    }
                }
            }
        }
        (faces, points)
    }

    /// A derived part, coloured by `col` (cell values per zone); None (with a note) when it
    /// cannot be made.
    fn build_part(&mut self, p: &DerivedPart, col: Option<&[Option<Vec<f64>>]>, edges: bool) -> Option<Built> {
        let name = &p.name;
        let sampler = || col.map(|v| Sampler::from_cells(self.set, v));
        let built = match &p.shape {
            PartShape::Plane { origin, normal, repeat } => {
                let n = crate::geom::norm(*normal);
                if !(n > 0.0 && n.is_finite()) {
                    self.note(format!("The plane \"{name}\" has no direction: give its normal a length"));
                    return None;
                }
                let along = crate::geom::scale(*normal, 1.0 / n);
                let (mut surface, mut lines) = (Valued::<TriSurface>::default(), LineSet::default());
                let offsets = repeat.offsets();
                for d in &offsets {
                    let s = section::section_with(self.set, crate::geom::add(*origin, crate::geom::scale(along, *d)), *normal, col, edges, true);
                    surface.append(s.surface);
                    if edges {
                        append_lines(&mut lines, s.edges);
                    }
                }
                if surface.triangles() == 0 {
                    let text = if offsets.len() > 1 { format!("None of the planes \"{name}\" cuts the domain") } else { format!("The plane \"{name}\" misses the domain") };
                    self.note(text);
                }
                Built::Surface(surface, edges.then_some(lines))
            }
            PartShape::Grid { origin, u, v, resolution } => {
                let g = parts::grid_in_flow(self.set, *origin, *u, *v, *resolution, sampler().as_ref());
                if g.triangles() == 0 {
                    self.note(format!("The sample grid \"{name}\" lies outside the flow"));
                }
                Built::Surface(g, None)
            }
            PartShape::Isosurface { field, value, repeat, smooth_geometry } => {
                let f = match self.per_zone(field) {
                    Ok(f) => f,
                    Err(e) => {
                        self.note(e);
                        return None;
                    }
                };
                let values: Vec<f64> = repeat.offsets().iter().map(|d| value + d).collect();
                let mut s = Valued::<TriSurface>::default();
                for v in &values {
                    let mut one = iso::isosurface(self.set, &f, *v, col);
                    iso::smooth_geometry(&mut one, *smooth_geometry);
                    s.append(one);
                }
                if s.triangles() == 0 {
                    let shown: Vec<String> = values.iter().map(|v| num(*v)).collect();
                    self.note(format!("The isosurface \"{name}\" is empty: {} never equals {}", field.label(), shown.join(" or ")));
                }
                Built::Surface(s, None)
            }
            PartShape::Threshold { field, min, max, mode } => {
                let f = match self.per_zone(field) {
                    Ok(f) => f,
                    Err(e) => {
                        self.note(e);
                        return None;
                    }
                };
                let (mut surface, mut lines, mut cells) = (Valued::<TriSurface>::default(), LineSet::default(), 0);
                for (a, b) in mode.ranges(*min, *max) {
                    let t = threshold::threshold(self.set, &f, a, b, col, edges);
                    cells += t.cells;
                    surface.append(t.surface);
                    append_lines(&mut lines, t.edges);
                }
                if cells == 0 {
                    let range = match mode {
                        fluidcraft_case::scene::ThresholdMode::Between => format!("between {} and {}", num(*min), num(*max)),
                        fluidcraft_case::scene::ThresholdMode::Above => format!("above {}", num(*max)),
                        fluidcraft_case::scene::ThresholdMode::Below => format!("below {}", num(*min)),
                        fluidcraft_case::scene::ThresholdMode::Outside => format!("below {} or above {}", num(*min), num(*max)),
                    };
                    self.note(format!("The threshold \"{name}\" is empty: no cell has {} {range}", field.label()));
                }
                Built::Surface(surface, edges.then_some(lines))
            }
            PartShape::Sphere { .. } | PartShape::Cuboid { .. } | PartShape::TurnedBox { .. } | PartShape::Cylinder { .. } => {
                let Some(level) = parts::signed_distance(&p.shape) else {
                    self.note(format!("\"{name}\" has no size: give it a radius or a length"));
                    return None;
                };
                let s = iso::implicit(self.set, &|x| -level(x), col);
                if s.triangles() == 0 {
                    self.note(format!("\"{name}\" lies outside the flow"));
                }
                Built::Surface(s, None)
            }
            PartShape::Stl { .. } => {
                let Some(g) = self.parts.meshes.iter().find(|g| g.name == *name) else {
                    self.note(format!("The surface file of \"{name}\" could not be read"));
                    return None;
                };
                let s = parts::triangles_in_flow(self.set, g, sampler().as_ref());
                if s.triangles() == 0 {
                    self.note(format!("\"{name}\" lies outside the flow"));
                }
                Built::Surface(s, None)
            }
            PartShape::Line { from, to, points } => {
                let l = parts::polyline(self.set, &parts::line_points(*from, *to, *points), sampler().as_ref());
                if l.lines() == 0 {
                    self.note(format!("The line \"{name}\" lies outside the flow"));
                }
                Built::Lines(l)
            }
            PartShape::Point { at } => {
                let size = self.set.bounds().map_or(0.01, |(lo, hi)| 0.02 * crate::geom::norm(crate::geom::sub(hi, lo)));
                if parts::locator(self.set).at(*at).is_none() {
                    self.note(format!("The point \"{name}\" lies outside the flow"));
                }
                Built::Lines(parts::marker(*at, size, sampler().as_ref()))
            }
        };
        Some(built)
    }

    fn displayer(&mut self, disp: &Displayer) {
        if let Shape::ParticleTracks { injectors, tracks, parcels } = &disp.shape {
            return self.particle_tracks(disp, injectors, *tracks, *parcels);
        }
        // the colour field, if any and if it can be read
        let colour: Option<(FieldRef, ColorScaleSpec, PerZone)> = match &disp.color {
            ColorBy::Solid { .. } => None,
            ColorBy::Field { field, scale } => match self.per_zone(field) {
                Ok(v) => Some((field.clone(), scale.clone(), v)),
                Err(e) => {
                    self.note(e);
                    None
                }
            },
        };
        let col = colour.as_ref().map(|c| c.2.as_slice());
        let name = &disp.name;
        let mut tris: Vec<Valued<TriSurface>> = vec![];
        // in step with `tris`: the boundaries or parts their triangles belong to (Source::surfaces)
        let mut named: Vec<Names> = vec![];
        let mut lines: Vec<(Valued<LineSet>, f32)> = vec![];
        let mut edges: Option<LineSet> = None;
        match &disp.shape {
            Shape::Model { path, placement } => {
                if matches!(disp.color, ColorBy::Field { .. }) {
                    self.note(format!("\"{name}\": a 3D model shows its own colours, not a field's"));
                }
                match crate::model::load(path) {
                    Ok(m) => self.model(disp, &m, placement),
                    Err(e) => self.note(format!("\"{name}\": {e}")),
                }
                return;
            }
            Shape::Surfaces { names } => {
                let (walls, derived) = self.split(names);
                if names.is_empty() || !walls.is_empty() {
                    let s = surface::surfaces(self.set, &walls, self.geometry, col, disp.edges);
                    for m in &s.missing {
                        self.note(format!("No surface \"{m}\" in this solution"));
                    }
                    if s.surface.triangles() == 0 && s.missing.is_empty() {
                        self.note(format!("\"{name}\": the solution has no walls or parts to draw"));
                    }
                    tris.push(s.surface);
                    named.push(s.names);
                    edges = disp.edges.then_some(s.edges);
                }
                for p in derived {
                    match self.build_part(p, col, disp.edges) {
                        Some(Built::Surface(t, e)) => {
                            tris.push(t);
                            named.push(vec![(0, p.name.clone())]);
                            if let Some(e) = e {
                                let mut all = Valued { prim: edges.take().unwrap_or_default(), values: vec![] };
                                all.append(Valued { prim: e, values: vec![] });
                                edges = Some(all.prim);
                            }
                        }
                        Some(Built::Lines(l)) => lines.push((l, width(disp, 3.0))),
                        None => {}
                    }
                }
            }
            Shape::Section { origin, normal } => {
                let s = section::section_with(self.set, *origin, *normal, col, disp.edges, true);
                if s.surface.triangles() == 0 {
                    self.note(format!("The section plane \"{name}\" misses the domain"));
                }
                tris.push(s.surface);
                edges = disp.edges.then_some(s.edges);
            }
            Shape::Isosurface { field, value } => match self.per_zone(field) {
                Err(e) => self.note(e),
                Ok(f) => {
                    let mut s = iso::isosurface(self.set, &f, *value, col);
                    iso::smooth_geometry(&mut s, disp.smooth_geometry);
                    if s.triangles() == 0 {
                        let unit = self.values.unit(&field.name);
                        let range = match self.values.range(field) {
                            Some((lo, hi)) => {
                                format!(": it runs from {} to {} {unit}", num(lo), num(hi))
                            }
                            None => String::new(),
                        };
                        self.note(
                            format!("The isosurface \"{name}\" is empty: {} never equals {} {unit}{range}", field.label(), num(*value)).replace("  ", " ").replace(" :", ":"),
                        );
                    }
                    tris.push(s);
                }
            },
            Shape::Threshold { field, min, max } => match self.per_zone(field) {
                Err(e) => self.note(e),
                Ok(f) => {
                    let t = threshold::threshold(self.set, &f, *min, *max, col, disp.edges);
                    if t.cells == 0 {
                        let unit = self.values.unit(&field.name);
                        self.note(
                            format!("The threshold \"{name}\" is empty: no cell has {} between {} and {} {unit}", field.label(), num(*min), num(*max)).trim_end().to_string(),
                        );
                    }
                    tris.push(t.surface);
                    edges = disp.edges.then_some(t.edges);
                }
            },
            Shape::Streamlines { field, seeds, direction, max_length, step, max_steps } => {
                if let Some(u) = self.vectors(field) {
                    let pts = match seeds {
                        Seeds::Surfaces { names, count } => {
                            let (faces, points) = self.faces(names);
                            let mut p = stream::seeds_on_faces(&faces, *count, true);
                            p.extend(points);
                            p
                        }
                        _ => stream::seed_points(self.set, seeds, self.geometry).0,
                    };
                    let paths = stream::trace_with(self.set, &u, &pts, *direction, *max_length, stream::Integration::from_settings(*step, *max_steps));
                    if paths.is_empty() {
                        self.note(format!("None of the seeds of \"{name}\" lie in the flow"));
                    }
                    let c = col.map(|v| Sampler::from_cells(self.set, v));
                    lines.push((stream::lines(&paths, c.as_ref()), width(disp, 2.0)));
                }
            }
            Shape::SurfaceStreamlines { field, on, count, direction, max_length } => {
                if let Some(u) = self.vectors(field) {
                    let (faces, points) = self.faces(on);
                    if !points.is_empty() {
                        self.note(format!("\"{name}\": streamlines follow surfaces; lines and points are left out"));
                    }
                    let paths = surfstream::trace(&faces, &u, *count, *direction, *max_length);
                    if paths.is_empty() && !faces.is_empty() {
                        self.note(format!("\"{name}\": no flow along the surfaces to follow"));
                    }
                    let c = col.map(|v| Sampler::from_cells(self.set, v));
                    lines.push((surfstream::lines(&paths, c.as_ref()), width(disp, 2.0)));
                }
            }
            // drawn by particle_tracks
            Shape::ParticleTracks { .. } => {}
            Shape::Vectors { field, at, scale, spacing, solid, projected, uniform } => {
                let style = glyph::ArrowStyle { solid: *solid, projected: *projected, uniform: *uniform };
                if let Some(u) = self.vectors(field) {
                    let c = col.map(|v| Sampler::from_cells(self.set, v));
                    let a = match at {
                        VectorSites::Section { origin, normal } => glyph::on_section(self.set, &u, *origin, *normal, *spacing, *scale, c.as_ref(), style),
                        VectorSites::Surfaces { names } => {
                            let (mut faces, points) = self.faces(names);
                            faces.extend(parts::point_faces(&points, [1.0, 0.0, 0.0]));
                            glyph::on_surfaces(&faces, &u, *spacing, *scale, c.as_ref(), style)
                        }
                    };
                    if a.count == 0 {
                        self.note(format!("\"{name}\" has no arrows: no place for them lies in the flow"));
                    }
                    match a.solid {
                        Some(cones) => tris.push(cones),
                        None => lines.push((a.lines, width(disp, 1.5))),
                    }
                }
            }
        }
        // values carried from cell centres to corners by the cells' gradients can overshoot near
        // walls: a field never negative in any cell (a velocity magnitude, turbulent kinetic
        // energy) is drawn never negative either
        if colour.as_ref().and_then(|c| cell_min(&c.2)).is_some_and(|lo| lo >= 0.0) {
            let fix = |v: &mut f64| {
                if *v < 0.0 {
                    *v = 0.0;
                }
            };
            tris.iter_mut().for_each(|t| t.values.iter_mut().for_each(fix));
            lines.iter_mut().for_each(|(l, _)| l.values.iter_mut().for_each(fix));
        }
        // "Cell values": each triangle flat in its cell's colour; contour lines still follow the
        // smooth field (flat triangles have no crossings to draw)
        let mut smooth = None;
        if let Some((_, spec, cells)) = colour.as_ref().filter(|c| c.1.fill == Fill::CellValues && !matches!(disp.shape, Shape::Vectors { .. })) {
            if tris.iter().any(|t| !t.values.is_empty()) {
                let sampler = Sampler::from_cells(self.set, cells);
                let flat = tris.iter().map(|t| cellfill::flat(t, &sampler)).collect();
                if spec.contour_lines {
                    smooth = Some(std::mem::replace(&mut tris, flat));
                } else {
                    tris = flat;
                }
            }
        }
        // the shapes without names of their own (sections, isosurfaces, arrows) are the displayer's
        named.resize(tris.len(), vec![]);
        self.emit(disp, colour.as_ref().map(|c| (&c.0, &c.1)), (tris, named), smooth, lines, edges);
    }

    /// A 3D model, one primitive per material, placed in the case's frame.
    fn model(&mut self, disp: &Displayer, m: &crate::model::Model, placement: &fluidcraft_case::scene::Placement) {
        let opacity = disp.opacity.clamp(0.0, 1.0) as f32;
        let own = match &disp.color {
            ColorBy::Solid { rgb } => *rgb,
            ColorBy::Field { .. } => NEUTRAL,
        };
        let f = |p: [f32; 3]| p.map(|v| v as f64);
        for g in m.groups.iter().filter(|g| !g.indices.is_empty()) {
            let positions = g.positions.iter().map(|p| placement.apply(f(*p)).map(|v| v as f32)).collect();
            let normals = g
                .normals
                .iter()
                .map(|n| {
                    let q = placement.turn(f(*n));
                    let l = crate::geom::norm(q).max(1e-30);
                    q.map(|v| (v / l) as f32)
                })
                .collect();
            let (rgb, a) = g.material.as_ref().map_or((own, 1.0), |m| (m.color, m.opacity));
            let t = TriSurface { positions, normals, indices: g.indices.clone(), values: vec![], scale: None, color: [rgb[0], rgb[1], rgb[2], opacity * a] };
            self.d.materials.resize(self.d.primitives.len(), None);
            self.d.materials.push(g.material.clone());
            self.d.primitives.push(Primitive::Triangles(t));
        }
    }

    /// A "Particle tracks" displayer: the run's particle paths and parcels, coloured by a
    /// particle quantity or by a flow field sampled along them.
    fn particle_tracks(&mut self, disp: &Displayer, injectors: &[String], tracks: bool, parcels: bool) {
        let Some(r) = self.set.particles.clone() else {
            self.note(format!("\"{}\": this solution has no particles (give the physics the particle model and an injector, then run, or use particles.track)", disp.name));
            return;
        };
        for n in injectors.iter().filter(|n| !r.injectors.contains(n)) {
            self.note(format!("\"{}\": no injector \"{n}\" in this solution", disp.name));
        }
        let mut field_values = None;
        let mut colour = None;
        if let ColorBy::Field { field, scale } = &disp.color {
            match crate::tracks::quantity(&field.name) {
                Some(q) => colour = Some((field, scale, Some(q))),
                None => match self.per_zone(field) {
                    Ok(v) => {
                        field_values = Some(Sampler::from_cells(self.set, &v));
                        colour = Some((field, scale, None));
                    }
                    Err(e) => self.note(e),
                },
            }
        }
        let how = match (&colour, &field_values) {
            (Some((_, _, Some(q))), _) => crate::tracks::Colour::Quantity(*q),
            (_, Some(s)) => crate::tracks::Colour::Field(s),
            _ => crate::tracks::Colour::None,
        };
        let size = domain_bounds(self.set).map_or(0.01, |(lo, hi)| 0.005 * crate::geom::norm(crate::geom::sub(hi, lo)));
        let l = crate::tracks::lines(&r, injectors, tracks, parcels, how, size);
        if l.prim.positions.is_empty() {
            self.note(format!("\"{}\": no particle paths or parcels to draw", disp.name));
        }
        let first = self.d.scales.len();
        self.emit(disp, colour.map(|(f, s, _)| (f, s)), (vec![], vec![]), None, vec![(l, width(disp, 1.5))], None);
        // particle quantities are no fields: their unit comes from the list of them
        if let Some((f, spec, Some(q))) = colour.filter(|_| self.d.scales.len() > first) {
            let unit = fluidcraft_case::particles::TRACK_QUANTITIES[q].1;
            let shown = self.read_in(disp, spec, unit, f.is_temperature());
            let s = &mut self.d.scales[first];
            (s.unit, s.shown) = (unit.into(), shown);
        }
    }

    /// Put the displayer's primitives on its colour scale and into the drawing, each surface with
    /// its raw values and the names of the boundaries or parts its triangles belong to (`tris`:
    /// the surfaces, and in step with them those names). `smooth`, when given, are the same
    /// triangles with smooth values to draw contour lines on.
    fn emit(
        &mut self,
        disp: &Displayer,
        colour: Option<(&FieldRef, &ColorScaleSpec)>,
        (tris, named): (Vec<Valued<TriSurface>>, Vec<Names>),
        smooth: Option<Vec<Valued<TriSurface>>>,
        lines: Vec<(Valued<LineSet>, f32)>,
        edges: Option<LineSet>,
    ) {
        let opacity = disp.opacity.clamp(0.0, 1.0) as f32;
        let solid = match &disp.color {
            ColorBy::Solid { rgb } => *rgb,
            ColorBy::Field { .. } => NEUTRAL,
        };
        let color = [solid[0], solid[1], solid[2], opacity];
        let scale = colour.map(|(f, spec)| {
            let raw = tris.iter().flat_map(|t| t.values.iter()).chain(lines.iter().flat_map(|l| l.0.values.iter()));
            let s = self.scale(disp, f, spec, raw);
            self.d.scales.push(s);
            self.d.scales.len() - 1
        });
        let place = |values: &[f64], s: Option<&Scale>| -> Vec<f32> { s.map_or(vec![], |s| values.iter().map(|v| s.position(*v)).collect()) };
        let sc = scale.map(|i| self.d.scales[i].clone());
        // contour lines: one at each band edge, or ten steps on a smooth scale
        let steps = colour.filter(|c| c.1.contour_lines).map(|c| if c.1.levels > 1 { c.1.levels } else { 10 });
        let mut contours = LineSet::default();
        if let (Some(n), Some(smooth)) = (steps, &smooth) {
            for t in smooth.iter().filter(|t| !t.prim.indices.is_empty() && t.values.len() == t.prim.positions.len()) {
                let mut p = t.prim.clone();
                p.values = place(&t.values, sc.as_ref());
                append_lines(&mut contours, contour_lines(&p, n));
            }
        }
        for (t, surfaces) in tris.into_iter().zip(named.into_iter().chain(std::iter::repeat_with(Vec::new))) {
            if t.prim.indices.is_empty() {
                continue;
            }
            let mut p = t.prim;
            p.values = if t.values.len() == p.positions.len() { place(&t.values, sc.as_ref()) } else { vec![] };
            p.scale = if p.values.is_empty() { None } else { scale };
            p.color = color;
            if let (Some(n), false, None) = (steps, p.values.is_empty(), &smooth) {
                append_lines(&mut contours, contour_lines(&p, n));
            }
            let values = if p.values.is_empty() { vec![] } else { t.values.iter().map(|v| *v as f32).collect() };
            self.d.sources.resize(self.d.primitives.len(), Source::default());
            self.d.sources.push(Source { values, surfaces });
            self.d.primitives.push(Primitive::Triangles(p));
        }
        if !contours.positions.is_empty() {
            contours.color = [0.08, 0.08, 0.08, opacity];
            contours.width = width(disp, 1.2);
            self.d.primitives.push(Primitive::Lines(contours));
        }
        for (l, width) in lines {
            if l.prim.positions.is_empty() {
                continue;
            }
            let mut p = l.prim;
            p.values = if l.values.len() == p.positions.len() { place(&l.values, sc.as_ref()) } else { vec![] };
            p.scale = if p.values.is_empty() { None } else { scale };
            p.color = color;
            p.width = width;
            self.d.primitives.push(Primitive::Lines(p));
        }
        if let Some(mut e) = edges.filter(|e| !e.positions.is_empty()) {
            e.color = [EDGE[0], EDGE[1], EDGE[2], opacity];
            e.width = 1.0;
            self.d.primitives.push(Primitive::Lines(e));
        }
    }

    /// The unit the bar of `spec` is read in, for values in `own`: the one asked for, else the
    /// preferred one of its kind (Settings > Units); None for their own. A `temperature` counts from the
    /// zero of its unit.
    fn read_in(&mut self, disp: &Displayer, spec: &ColorScaleSpec, own: &str, temperature: bool) -> Option<ShownAs> {
        let asked = Some(spec.unit.trim()).filter(|u| !u.is_empty());
        let unit = asked.unwrap_or_else(|| units::shown_in(own));
        if unit == own {
            return None;
        }
        // (equal steps for each factor of ten are steps from absolute zero)
        let shown = match units::in_unit(own, temperature, unit) {
            Ok(s) if spec.log && s.is_shifted() => Err(format!("a log scale counts from absolute zero, and {unit} does not")),
            shown => shown,
        };
        if let (Err(e), Some(_)) = (&shown, asked) {
            self.note(format!("\"{}\": the colour bar is in {}: {e}", disp.name, if own.is_empty() { "plain numbers" } else { own }));
        }
        shown.ok()
    }

    /// The colour scale of displayer `disp` for field `f`; `raw` are the values it draws.
    fn scale<'v>(&mut self, disp: &Displayer, f: &FieldRef, spec: &ColorScaleSpec, raw: impl Iterator<Item = &'v f64>) -> Scale {
        let (mut vlo, mut vhi, mut vpos) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY);
        let mut negative = false;
        for v in raw.filter(|v| v.is_finite()) {
            vlo = vlo.min(*v);
            vhi = vhi.max(*v);
            if *v > 0.0 {
                vpos = vpos.min(*v);
            } else if *v < 0.0 {
                negative = true;
            }
        }
        let visible = (vlo <= vhi).then_some((vlo, vhi));
        let (mut min, mut max) = match spec.range {
            RangeSpec::Fixed { min, max } => (min, max),
            RangeSpec::Visible => visible.or_else(|| self.values.range(f)).unwrap_or((0.0, 1.0)),
            RangeSpec::Auto => self.values.range(f).or(visible).unwrap_or((0.0, 1.0)),
        };
        if spec.log && min <= 0.0 {
            min = if vpos.is_finite() { vpos } else { max.abs() * 1e-3 };
            if max <= min {
                max = min * 10.0;
            }
        }
        if spec.log && negative {
            self.note(format!("\"{}\": values of {} below zero cannot go on a log scale and show grey", disp.name, f.label()));
        }
        let title = if spec.title.trim().is_empty() { f.label() } else { spec.title.trim().to_string() };
        let unit = self.values.unit(&f.name);
        Scale {
            title,
            shown: self.read_in(disp, spec, &unit, f.is_temperature()),
            unit,
            map: spec.map.clone(),
            min,
            max,
            levels: spec.levels,
            log: spec.log,
            reversed: spec.reversed,
            labels: spec.labels,
            hidden: spec.hide_bar,
            orientation: spec.orientation,
            anchor: spec.anchor,
            format: spec.format,
        }
    }
}

/// The bounding box of every zone in the global frame, for a renderer's camera before anything
/// is drawn.
pub fn domain_bounds(set: &FieldSet) -> Option<(V3, V3)> {
    set.bounds()
}

/// Is this a lattice solution (parts come from [`Geometry`], not from boundary patches)?
pub fn has_lattice(set: &FieldSet) -> bool {
    set.zones.iter().any(|z| matches!(z.mesh, ZoneMesh::Lattice { .. }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interp::tests::{lattice_set, poly_set};
    use fluidcraft_case::scene::{Colormap, Component, Seeds, StreamDirection};

    fn mid_plane(field: FieldRef, range: RangeSpec) -> Displayer {
        Displayer::new(
            "Mid plane",
            Shape::Section { origin: [0.5, 0.25, 0.25], normal: [0.0, 0.0, 1.0] },
            ColorBy::Field { field, scale: ColorScaleSpec { range, ..Default::default() } },
        )
    }

    fn ux(x: V3) -> V3 {
        [1.0 + x[0], 0.0, 0.0]
    }

    #[test]
    fn contour_lines_cross_where_the_value_does() {
        // a unit square, value = x on the scale: lines at x = 0.25, 0.5, 0.75
        let t = TriSurface {
            positions: vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
            indices: vec![0, 1, 2, 0, 2, 3],
            values: vec![0.0, 1.0, 1.0, 0.0],
            ..TriSurface::default()
        };
        let l = contour_lines(&t, 4);
        assert_eq!(l.strips.len() - 1, 6, "three levels across two triangles");
        for seg in l.strips.windows(2) {
            let (a, b) = (l.positions[seg[0] as usize], l.positions[seg[1] as usize - 1]);
            assert!((a[0] - b[0]).abs() < 1e-6 && [0.25, 0.5, 0.75].iter().any(|x| (a[0] - x).abs() < 1e-6), "{a:?} {b:?}");
            assert!(a[2] > 0.0 && a[2] < 0.1, "lifted a little off the surface: {a:?}");
        }
        // in a scene: one dark line set beside the section, the scene's text and background carried
        let set = lattice_set([10, 5, 5], [0.0; 3], 0.1, |x| x[1], ux);
        let mut disp = mid_plane(FieldRef::component("Velocity", Component::X), RangeSpec::Auto);
        let ColorBy::Field { scale, .. } = &mut disp.color else { panic!() };
        scale.contour_lines = true;
        scale.levels = 5;
        let scene = FieldScene { outline: false, background: Some([0.0; 3]), annotations: vec![fluidcraft_case::scene::Annotation::new("Wake")], ..FieldScene::with(disp) };
        let d = draw(&scene, &set, &set, &[]);
        assert_eq!(d.primitives.len(), 2);
        let Primitive::Lines(c) = &d.primitives[1] else { panic!("no contour lines") };
        assert!(c.strips.len() > 4 && c.values.is_empty() && c.color[0] < 0.2);
        assert_eq!((d.background, d.annotations.len(), d.background_or([9; 4])), (Some([0.0; 3]), 1, [0, 0, 0, 255]));
    }

    #[test]
    fn cell_values_fill_each_cell_in_its_own_colour() {
        let fx = FieldRef::component("Velocity", Component::X);
        let cell_fill = |shape: Shape, contour_lines: bool| {
            let scale = ColorScaleSpec { fill: Fill::CellValues, contour_lines, range: RangeSpec::Fixed { min: 1.0, max: 2.0 }, ..Default::default() };
            FieldScene { outline: false, ..FieldScene::with(Displayer::new("d", shape, ColorBy::Field { field: fx.clone(), scale })) }
        };
        let shapes = [
            Shape::Section { origin: [0.5, 0.25, 0.25], normal: [0.3, 0.2, 1.0] },
            Shape::Isosurface { field: FieldRef::new("f"), value: 0.27 },
            Shape::Threshold { field: FieldRef::new("f"), min: 0.0, max: 0.3 },
            Shape::Surfaces { names: vec!["ymin".into(), "zmax".into()] },
        ];
        let lattice = lattice_set([10, 5, 5], [0.0; 3], 0.1, |x| x[1], ux);
        let poly = poly_set([10, 5, 5], [0.0; 3], [1.0, 0.5, 0.5], 0.3, |x| x[1], ux);
        let cells: Vec<f64> = Values::scalar(&poly, 0, &fx).unwrap();
        for (which, set) in [("lattice", &lattice), ("poly", &poly)] {
            for shape in &shapes {
                if which == "lattice" && matches!(shape, Shape::Surfaces { .. }) {
                    continue; // a lattice has no boundary patches
                }
                let d = draw(&cell_fill(shape.clone(), false), set, set, &[]);
                let s = &d.scales[0];
                let Some(Primitive::Triangles(t)) = d.primitives.first() else { panic!("{which} {shape:?}: no triangles, {:?}", d.notes) };
                assert!(t.indices.len() >= 3, "{which} {shape:?}: empty");
                let mut distinct = vec![];
                for tri in t.indices.as_chunks::<3>().0.iter() {
                    let tri: [u32; 3] = *tri;
                    let v = tri.map(|i| t.values[i as usize]);
                    assert!(v[0] == v[1] && v[1] == v[2], "{which} {shape:?}: one colour a triangle, {v:?}");
                    let c = tri.map(|i| t.positions[i as usize]);
                    let x = (c[0][0] + c[1][0] + c[2][0]) as f64 / 3.0;
                    if which == "lattice" {
                        // the cell holding the centre: 1 + its centre's x
                        let want = 1.0 + ((x / 0.1).floor().clamp(0.0, 9.0) + 0.5) * 0.1;
                        assert!((v[0] - s.position(want)).abs() < 1e-5, "{shape:?} at x {x}: {} vs {want}", v[0]);
                    } else {
                        assert!(cells.iter().any(|c| (s.position(*c) - v[0]).abs() < 1e-6), "{shape:?}: {} is no cell's value", v[0]);
                    }
                    if !distinct.iter().any(|d: &f32| (d - v[0]).abs() < 1e-6) {
                        distinct.push(v[0]);
                    }
                }
                assert!(distinct.len() > 3, "{which} {shape:?}: several cells, {distinct:?}");
            }
        }
        // contour lines still follow the smooth field
        // (7 bands: band edges between the lattice nodes, where the corner values sit)
        let mut scene = cell_fill(shapes[0].clone(), true);
        let ColorBy::Field { scale, .. } = &mut scene.displayers[0].color else { panic!() };
        scale.levels = 7;
        let d = draw(&scene, &lattice, &lattice, &[]);
        let Some(Primitive::Lines(c)) = d.primitives.get(1) else { panic!("no contour lines") };
        assert!(c.strips.len() > 4);
        // the smooth fill (the default) is unchanged: vertices shared, values blended
        let d = draw(&FieldScene::with(mid_plane(fx.clone(), RangeSpec::Auto)), &lattice, &lattice, &[]);
        let Primitive::Triangles(t) = &d.primitives[0] else { panic!() };
        assert!(t.positions.len() < t.indices.len());
    }

    #[test]
    fn the_colour_bar_takes_its_title_number_count_and_can_hide() {
        let set = lattice_set([10, 5, 5], [0.0; 3], 0.1, |x| x[1], ux);
        let mut disp = mid_plane(FieldRef::component("Velocity", Component::X), RangeSpec::Auto);
        let ColorBy::Field { scale, .. } = &mut disp.color else { panic!() };
        scale.title = " Speed along X ".into();
        scale.labels = 7;
        scale.hide_bar = true;
        let d = draw(&FieldScene::with(disp), &set, &set, &[]);
        let s = &d.scales[0];
        assert_eq!((s.title.as_str(), s.unit.as_str(), s.labels, s.hidden), ("Speed along X", "m/s", 7, true));
        // a hidden bar still colours: the section keeps its values on the scale
        let Primitive::Triangles(t) = &d.primitives[0] else { panic!("not triangles") };
        assert_eq!((t.scale, t.values.len()), (Some(0), t.positions.len()));
    }

    /// The flow round a wing section in a domain 200 chords across: its picture starts at the wing,
    /// where all of it is a disc in one colour. A picture of the wing alone shows what it draws.
    #[test]
    fn a_scene_starts_at_a_body_that_is_tiny_in_its_domain() {
        use crate::data::{Field, FieldKind, Zone};
        use fluidcraft_case::scene::View;
        let mut spec = fluidcraft_mesh::airfoil::AirfoilSpec::new("0012", 1.0);
        (spec.around, spec.radius) = (120, 100.0);
        let mesh = fluidcraft_mesh::gmsh::parse(&fluidcraft_mesh::airfoil::generate(&spec).unwrap().msh, 0.01).unwrap();
        let n = mesh.n_cells();
        let zone = Zone {
            name: "Air".into(),
            mesh: ZoneMesh::Poly(Arc::new(mesh)),
            transform: Transform::default(),
            mask: Arc::new(vec![fluidcraft_case::field::CellType::Active; n]),
            fields: vec![Field::new("Velocity", "m/s", FieldKind::Vector, vec![1.0; 3 * n])],
        };
        let set = FieldSet { zones: vec![zone], ..Default::default() };
        let speed = || ColorBy::Field { field: FieldRef::new("Velocity"), scale: ColorScaleSpec::default() };
        let d = draw(&FieldScene::with(Displayer::new("Flow", Shape::Section { origin: [0.5, 0.0, 0.005], normal: [0.0, 0.0, 1.0] }, speed())), &set, &set, &[]);
        assert!(d.bounds.unwrap().1[0] > 90.0, "all of it is drawn: {:?}", d.bounds);
        let (lo, hi) = d.focus.unwrap();
        assert!((lo[0] + 1.0).abs() < 1e-5 && (hi[0] - 2.0).abs() < 1e-5 && hi[1] > 1.0 && hi[1] < 1.1, "{lo:?} {hi:?}");
        let cam = crate::raster::view_camera(&d, &View::Top, &crate::raster::RenderOptions::default());
        assert!((cam.target[0] - 0.5).abs() < 1e-4 && cam.eye[2] < 10.0, "{cam:?}");
        let wing = Displayer::new("Wing", Shape::Surfaces { names: vec!["wall_airfoil".into()] }, speed());
        let d = draw(&FieldScene { outline: false, ..FieldScene::with(wing) }, &set, &set, &[]);
        assert!(d.bounds.unwrap().1[0] < 1.1 && d.focus.is_none(), "{:?} {:?}", d.bounds, d.focus);
    }

    #[test]
    fn a_section_coloured_by_velocity_x() {
        for set in [lattice_set([10, 5, 5], [0.0; 3], 0.1, |x| x[1], ux), poly_set([10, 5, 5], [0.0; 3], [1.0, 0.5, 0.5], 0.3, |x| x[1], ux)] {
            let scene = FieldScene { outline: false, ..FieldScene::with(mid_plane(FieldRef::component("Velocity", Component::X), RangeSpec::Auto)) };
            let d = draw(&scene, &set, &set, &[]);
            assert!(d.notes.is_empty(), "{:?}", d.notes);
            assert_eq!(d.primitives.len(), 1);
            assert_eq!(d.scales.len(), 1);
            let s = &d.scales[0];
            assert_eq!((s.title.as_str(), s.unit.as_str(), s.map.clone()), ("Velocity: x", "m/s", Colormap::BlueRed));
            // Auto: the range over the solution's cells, 1 + the cell centres' x
            let (lo, hi) = set.solver_range(&FieldRef::component("Velocity", Component::X)).unwrap();
            assert_eq!((s.min, s.max), (lo, hi));
            let Primitive::Triangles(t) = &d.primitives[0] else { panic!("not triangles") };
            assert_eq!((t.scale, t.values.len()), (Some(0), t.positions.len()));
            // each vertex sits on the scale where its value 1 + x does
            for (p, v) in t.positions.iter().zip(&t.values) {
                let want = s.position(1.0 + p[0] as f64);
                assert!((v - want).abs() < 1e-5, "{p:?}: {v} vs {want}");
            }
            assert_eq!(t.color[3], 1.0);
            let (blo, bhi) = d.bounds.unwrap();
            assert!(blo[0] < 1e-6 && bhi[0] > 1.0 - 1e-6 && (blo[2] - 0.25).abs() < 1e-6);
            // Visible: what the section shows, x from 0 to 1 at the vertices
            let d = draw(&FieldScene::with(mid_plane(FieldRef::component("Velocity", Component::X), RangeSpec::Visible)), &set, &set, &[]);
            assert!((d.scales[0].min - 1.0).abs() < 1e-9 && (d.scales[0].max - 2.0).abs() < 1e-9, "{:?}", d.scales[0]);
            // the outline: 6 strips a zone
            let Some(Primitive::Lines(o)) = d.primitives.last() else { panic!("no outline") };
            assert_eq!(o.strips.len(), 7);
        }
    }

    #[test]
    fn clip_planes_and_mirrors_shape_what_a_displayer_draws() {
        use fluidcraft_case::scene::{ClipPlane, Mirror, MirrorAxis};
        let set = lattice_set([8, 4, 4], [0.0; 3], 0.125, |x| x[0], ux);
        let plane = |name: &str| Displayer::new(name, Shape::Section { origin: [0.5, 0.25, 0.25], normal: [0.0, 0.0, 1.0] }, ColorBy::default());
        let extent = |d: &Drawing, axis: usize| {
            let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
            for (p, o) in d.primitives.iter().zip(&d.origins) {
                if let (Primitive::Triangles(t), Some(_)) = (p, o) {
                    for q in &t.positions {
                        lo = lo.min(q[axis]);
                        hi = hi.max(q[axis]);
                    }
                }
            }
            (lo, hi)
        };
        let mut scene = FieldScene { outline: false, displayers: vec![plane("A"), Displayer { clipped: false, ..plane("B") }], ..Default::default() };
        let whole = draw(&scene, &set, &set, &[]);
        let (_, hi) = extent(&whole, 0);
        assert!(hi > 0.99);
        // hide X > 0.5: the first displayer stops there, the one that is not clipped does not
        scene.clip = vec![ClipPlane::across(0, 0.5, true)];
        let d = draw(&scene, &set, &set, &[]);
        let ends: Vec<f32> = d
            .primitives
            .iter()
            .zip(&d.origins)
            .filter_map(|(p, o)| match (p, o) {
                (Primitive::Triangles(t), Some(_)) => Some(t.positions.iter().map(|q| q[0]).fold(f32::NEG_INFINITY, f32::max)),
                _ => None,
            })
            .collect();
        assert_eq!(ends.len(), 2);
        assert!((ends[0] - 0.5).abs() < 1e-5 && ends[1] > 0.99, "{ends:?}");
        // a switched-off plane clips nothing
        scene.clip[0].enabled = false;
        assert!(extent(&draw(&scene, &set, &set, &[]), 0).1 > 0.99);
        // a mirror about X = 0 draws a copy reaching to -1; the scene's own list adds Y = 0 too
        scene.clip.clear();
        scene.displayers[0].mirror = Some(Mirror { normal: MirrorAxis::X, at: 0.0 });
        let d = draw(&scene, &set, &set, &[]);
        assert!(extent(&d, 0).0 < -0.99);
        assert_eq!(d.origins.iter().filter(|o| **o == Some(0)).count(), 2, "the original and its copy");
        scene.mirror_at_symmetry = true;
        let d = draw_mirrored(&scene, &set, &set, &[], Parts::default(), &[Mirror { normal: MirrorAxis::Y, at: 0.0 }]);
        assert!(extent(&d, 1).0 < -0.2);
        assert_eq!(d.origins.iter().filter(|o| **o == Some(0)).count(), 4);
        // without the check box the setup's planes are not used
        scene.mirror_at_symmetry = false;
        assert_eq!(draw_mirrored(&scene, &set, &set, &[], Parts::default(), &[Mirror { normal: MirrorAxis::Y, at: 0.0 }]).origins.iter().filter(|o| **o == Some(0)).count(), 2);
    }

    #[test]
    fn a_missing_field_is_a_note_not_a_panic() {
        let set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |x| x[0], ux);
        let mut scene = FieldScene::with(mid_plane(FieldRef::new("Q-criterion"), RangeSpec::Auto));
        scene.displayers.push(Displayer::new("Vortices", Shape::Isosurface { field: FieldRef::new("Q-criterion"), value: 1.0 }, ColorBy::default()));
        scene.displayers.push(Displayer::new("Up there", Shape::Section { origin: [0.0, 0.0, 9.0], normal: [0.0, 0.0, 1.0] }, ColorBy::default()));
        scene.displayers.push(Displayer::new(
            "Streams",
            Shape::Streamlines {
                field: "Pressure".into(),
                seeds: Seeds::Line { from: [0.0; 3], to: [1.0; 3], count: 3 },
                direction: StreamDirection::Both,
                max_length: 0.0,
                step: 0.0,
                max_steps: 0,
            },
            ColorBy::default(),
        ));
        let d = draw(&scene, &set, &set, &[]);
        assert!(d.notes.contains(&"No field \"Q-criterion\" in this solution".to_string()), "{:?}", d.notes);
        assert!(d.notes.contains(&"The section plane \"Up there\" misses the domain".to_string()), "{:?}", d.notes);
        assert!(d.notes.contains(&"No field \"Pressure\" in this solution".to_string()), "{:?}", d.notes);
        assert_eq!(d.notes.iter().filter(|n| n.contains("Q-criterion")).count(), 1, "said once");
        // the mid plane still draws, in one colour, with no scale
        assert!(d.scales.is_empty());
        let Primitive::Triangles(t) = &d.primitives[0] else { panic!() };
        assert!(t.values.is_empty() && t.scale.is_none() && !t.indices.is_empty());
    }

    #[test]
    fn every_shape_draws() {
        let set = lattice_set([12, 6, 6], [0.0; 3], 1.0 / 12.0, |x| x[0], ux);
        let by_x = ColorBy::Field { field: FieldRef::new("f"), scale: ColorScaleSpec { range: RangeSpec::Fixed { min: 0.0, max: 2.0 }, levels: 8, ..Default::default() } };
        let mut iso = Displayer::new("Iso", Shape::Isosurface { field: FieldRef::new("f"), value: 0.5 }, ColorBy::Solid { rgb: [1.0, 0.0, 0.0] });
        iso.opacity = 0.5;
        let mut thr = Displayer::new("Thr", Shape::Threshold { field: FieldRef::new("f"), min: 0.2, max: 0.4 }, by_x.clone());
        thr.edges = true;
        let scene = FieldScene {
            displayers: vec![
                iso,
                thr,
                Displayer::new(
                    "Streams",
                    Shape::Streamlines {
                        field: "Velocity".into(),
                        seeds: Seeds::Line { from: [0.1, 0.1, 0.25], to: [0.1, 0.4, 0.25], count: 4 },
                        direction: StreamDirection::Forward,
                        max_length: 0.0,
                        step: 0.0,
                        max_steps: 0,
                    },
                    by_x.clone(),
                ),
                Displayer::new(
                    "Arrows",
                    Shape::Vectors {
                        field: "Velocity".into(),
                        at: VectorSites::Section { origin: [0.5, 0.25, 0.25], normal: [0.0, 1.0, 0.0] },
                        scale: 0.0,
                        spacing: 0.0,
                        solid: false,
                        projected: false,
                        uniform: false,
                    },
                    by_x,
                ),
                Displayer::new("Walls", Shape::Surfaces { names: vec![] }, ColorBy::default()),
            ],
            outline: false,
            ..FieldScene::default()
        };
        let d = draw(&scene, &set, &set, &[]);
        // the lattice has no solid cells and no geometry: "Walls" has nothing to draw
        assert_eq!(d.notes, vec!["\"Walls\": the solution has no walls or parts to draw".to_string()]);
        let kinds: Vec<&str> = d.primitives.iter().map(|p| if let Primitive::Triangles(_) = p { "tris" } else { "lines" }).collect();
        assert_eq!(kinds, vec!["tris", "tris", "lines", "lines", "lines"]);
        assert_eq!(d.scales.len(), 3);
        assert!(d.scales.iter().all(|s| s.min == 0.0 && s.max == 2.0 && s.levels == 8 && s.title == "f" && s.unit == "Pa"));
        let Primitive::Triangles(t) = &d.primitives[0] else { panic!() };
        assert_eq!(t.color, [1.0, 0.0, 0.0, 0.5]);
        // the streamlines run with the flow to the far end, coloured by x
        let Primitive::Lines(l) = &d.primitives[3] else { panic!() };
        assert_eq!(l.strips.len(), 5);
        assert!(l.positions.iter().any(|p| p[0] > 0.99));
    }

    #[test]
    fn particle_tracks_draw_coloured_by_their_quantities() {
        use fluidcraft_case::particles::{ParticleResults, Track};
        let mut set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |x| x[0], ux);
        let by = |name: &str| ColorBy::Field { field: FieldRef::new(name), scale: ColorScaleSpec::default() };
        let tracks = |colour| FieldScene {
            displayers: vec![Displayer::new("Tracks", Shape::ParticleTracks { injectors: vec![], tracks: true, parcels: true }, colour)],
            outline: false,
            ..FieldScene::default()
        };
        // no particles yet: a note, nothing drawn
        let d = draw(&tracks(by("Residence time")), &set, &set, &[]);
        assert!(d.notes[0].contains("no particles"), "{:?}", d.notes);
        assert!(d.primitives.is_empty());
        set.particles = Some(Arc::new(ParticleResults {
            injectors: vec!["Spray".into()],
            tracks: vec![Track {
                injector: 0,
                diameter: 1e-4,
                fate: "in flow".into(),
                points: vec![[0.1; 3], [0.5, 0.1, 0.1], [0.9, 0.1, 0.1]],
                time: vec![0.0, 1.0, 2.0],
                speed: vec![1.0; 3],
                ..Default::default()
            }],
            ..Default::default()
        }));
        let d = draw(&tracks(by("Residence time")), &set, &set, &[]);
        assert!(d.notes.is_empty(), "{:?}", d.notes);
        assert_eq!(d.scales.len(), 1);
        assert_eq!((d.scales[0].unit.as_str(), d.scales[0].min, d.scales[0].max), ("s", 0.0, 2.0));
        let Primitive::Lines(l) = &d.primitives[0] else { panic!() };
        assert_eq!(l.positions.len(), 3);
        // or by a flow field along them: f = x
        let d = draw(&tracks(by("f")), &set, &set, &[]);
        let Primitive::Lines(l) = &d.primitives[0] else { panic!() };
        assert!(l.values.len() == 3 && l.values[0] < l.values[2]);
    }

    #[test]
    fn a_colour_bar_is_read_in_the_unit_its_scale_asks_for() {
        let mut set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |x| 300.0 + x[0], ux);
        let drawn = |set: &FieldSet, field: &str, scale: ColorScaleSpec| {
            let shape = Shape::Section { origin: [0.5; 3], normal: [0.0, 0.0, 1.0] };
            let mut d = draw(&FieldScene::with(Displayer::new("Plane", shape, ColorBy::Field { field: FieldRef::new(field), scale })), set, set, &[]);
            (d.scales.remove(0), d.notes)
        };
        let unit = |u: &str| ColorScaleSpec { unit: u.into(), ..Default::default() };
        for z in &mut set.zones {
            let f = z.fields.iter_mut().find(|f| f.name == "f").unwrap();
            (f.name, f.unit) = ("Temperature".into(), "K".into());
        }
        let (own, notes) = drawn(&set, "Temperature", unit(""));
        assert_eq!((own.heading().as_str(), notes), ("Temperature (K)", vec![]));
        // the values and what the scale spans stay as they are
        let (warm, notes) = drawn(&set, "Temperature", unit("°C"));
        assert_eq!((warm.heading().as_str(), notes), ("Temperature (°C)", vec![]));
        assert_eq!((warm.unit.as_str(), warm.min, warm.max), ("K", own.min, own.max));
        assert!(warm.numbers(5).iter().all(|(at, said)| (at - 273.15 - said.parse::<f64>().unwrap()).abs() < 1e-9));
        // what cannot be read in it says so, and keeps its own
        for (field, scale, why) in [("Temperature", unit("m/s"), "m/s"), ("Temperature", ColorScaleSpec { log: true, ..unit("°C") }, "absolute zero")] {
            let (s, notes) = drawn(&set, field, scale);
            assert_eq!(s.heading(), "Temperature (K)");
            assert!(notes.iter().any(|n| n.starts_with("\"Plane\": the colour bar is in K") && n.contains(why)), "{notes:?}");
        }
        // a field of yours in kelvin may be a difference, which is not 273 less in °C
        for z in &mut set.zones {
            z.fields.iter_mut().find(|f| f.name == "Temperature").unwrap().name = "Warming".into();
        }
        let (s, notes) = drawn(&set, "Warming", unit("°C"));
        assert_eq!((s.heading().as_str(), notes.len()), ("Warming (K)", 1));
    }

    #[test]
    fn log_scales_and_moved_zones() {
        let mut set = lattice_set([4, 4, 4], [0.0; 3], 0.25, |x| x[0] - 0.3, ux);
        set.zones[0].transform = Transform { rotation: [1.0, 0.0, 0.0, 0.0], translation: [0.0, 0.0, 10.0] };
        let disp = Displayer::new(
            "Plane",
            Shape::Section { origin: [0.5, 0.5, 10.5], normal: [0.0, 0.0, 1.0] },
            ColorBy::Field { field: FieldRef::new("f"), scale: ColorScaleSpec { log: true, range: RangeSpec::Visible, ..Default::default() } },
        );
        let d = draw(&FieldScene::with(disp), &set, &set, &[]);
        let s = &d.scales[0];
        assert!(s.log && s.min > 0.0 && s.max > s.min, "{s:?}");
        assert!(d.notes.iter().any(|n| n.contains("log scale")), "{:?}", d.notes);
        let (lo, hi) = d.bounds.unwrap();
        assert!(lo[2] >= 10.0 - 1e-6 && hi[2] <= 11.0 + 1e-6);
        assert!(has_lattice(&set) && domain_bounds(&set).is_some());
    }

    #[test]
    fn several_planes_grids_and_threshold_modes() {
        use fluidcraft_case::scene::{DerivedPart, Repeat, ThresholdMode};
        let set = lattice_set([24, 24, 24], [0.0; 3], 1.0 / 24.0, |x| x[0], ux);
        let area = |shape: PartShape| {
            let defs = vec![DerivedPart::new("P", shape)];
            let sc = FieldScene { displayers: vec![Displayer::new("P", Shape::Surfaces { names: vec!["P".into()] }, ColorBy::default())], outline: false, ..FieldScene::default() };
            let d = draw_with(&sc, &set, &set, &[], Parts { defs: &defs, meshes: &[] });
            match d.primitives.first() {
                Some(Primitive::Triangles(t)) => Valued { prim: t.clone(), values: vec![] }.area(),
                _ => 0.0,
            }
        };
        let plane = |repeat| PartShape::Plane { origin: [0.5, 0.5, 0.1], normal: [0.0, 0.0, 2.0], repeat };
        let one = area(plane(Repeat::Single));
        assert!((one - 1.0).abs() < 1e-3, "{one}");
        // three planes from 0.1 to 0.9 (offsets along the unit normal, not the given one)
        assert!((area(plane(Repeat::Range { count: 3, first: 0.0, last: 0.8 })) - 3.0).abs() < 1e-3);
        assert!((area(plane(Repeat::Delta { count: 4, start: 0.0, step: 0.2 })) - 4.0).abs() < 1e-3);
        // the third offset is out of the domain
        assert!((area(plane(Repeat::List { offsets: vec![0.0, 0.5, 5.0] })) - 2.0).abs() < 1e-3);
        let grid = area(PartShape::Grid { origin: [0.25, 0.25, 0.5], u: [0.5, 0.0, 0.0], v: [0.0, 0.5, 0.0], resolution: [11, 31] });
        assert!((grid - 0.25).abs() < 1e-6, "{grid}");
        // f = x: three isosurfaces at x = 0.25, 0.5, 0.75, each a unit square
        let iso = area(PartShape::Isosurface { field: FieldRef::new("f"), value: 0.5, repeat: Repeat::List { offsets: vec![-0.25, 0.0, 0.25] }, smooth_geometry: 0 });
        assert!((iso - 3.0).abs() < 0.05, "{iso}");
        // f = x: below 0.25 and above 0.75 hold half the cells together
        let t = |mode| area(PartShape::Threshold { field: FieldRef::new("f"), min: 0.25, max: 0.75, mode });
        let (between, above, below, outside) = (t(ThresholdMode::Between), t(ThresholdMode::Above), t(ThresholdMode::Below), t(ThresholdMode::Outside));
        assert!(between > 0.0 && above > 0.0 && below > 0.0);
        assert!((outside - (above + below)).abs() < 1e-9, "{outside} vs {above} + {below}");
    }

    #[test]
    fn surfaces_keep_their_names_and_raw_values_for_the_probe() {
        use crate::pick::{read, DrawingPick};
        use fluidcraft_case::scene::DerivedPart;
        // velocity x = 1 + x on a fixed scale that clamps at 1.5: the probe reads past it
        let set = poly_set([10, 5, 5], [0.0; 3], [1.0, 0.5, 0.5], 0.0, |x| x[1], ux);
        let defs = vec![DerivedPart::new("Cut", PartShape::Plane { origin: [0.5, 0.25, 0.1], normal: [0.0, 0.0, 1.0], repeat: Default::default() })];
        let scale = ColorScaleSpec { range: RangeSpec::Fixed { min: 1.0, max: 1.5 }, ..Default::default() };
        let by_ux = ColorBy::Field { field: FieldRef::component("Velocity", Component::X), scale };
        let walls = Displayer::new("Walls", Shape::Surfaces { names: vec!["zmax".into(), "ymin".into(), "Cut".into()] }, by_ux.clone());
        let section = Displayer::new("Across", Shape::Section { origin: [0.5, 0.25, 0.25], normal: [1.0, 0.0, 0.0] }, by_ux);
        let scene = FieldScene { displayers: vec![walls, section], outline: false, ..FieldScene::default() };
        let d = draw_with(&scene, &set, &set, &[], Parts { defs: &defs, meshes: &[] });
        assert!(d.notes.is_empty(), "{:?}", d.notes);
        assert_eq!(d.sources.len(), 3, "the walls, the derived part and the section");
        // the patches in the mesh's order, each from its first triangle on
        let names: Vec<&str> = d.sources[0].surfaces.iter().map(|(_, n)| n.as_str()).collect();
        assert_eq!(names, ["ymin", "zmax"]);
        assert_eq!((d.sources[0].surfaces[0].0, d.sources[0].surface(0)), (0, Some("ymin")));
        assert_eq!(d.sources[1].surfaces, vec![(0, "Cut".to_string())]);
        assert!(d.sources[2].surfaces.is_empty() && !d.sources[2].values.is_empty());
        let pick = DrawingPick::new(&d);
        // from above onto the top wall at x = 0.9: 1.9, beyond the scale's end
        let r = read(&d, &pick.hit(&d, [0.9, 0.3, 2.0], [0.0, 0.0, -1.0]).unwrap());
        assert_eq!((r.surface.as_deref(), r.displayer), (Some("zmax"), Some(0)));
        assert!((r.value - 1.9).abs() < 1e-3, "{r:?}");
        assert_eq!(r.field, Some(("Velocity: x".to_string(), "m/s".to_string())));
        assert_eq!(r.text(r.surface.as_deref(), 3), "Velocity x: 1.9 m/s at X 0.900, Y 0.300, Z 0.500 m (zmax)");
        // from the side onto the bottom wall (y = 0), and from below onto the derived part
        let r = read(&d, &pick.hit(&d, [0.2, -1.0, 0.3], [0.0, 1.0, 0.0]).unwrap());
        assert_eq!(r.surface.as_deref(), Some("ymin"));
        assert!((r.value - 1.2).abs() < 1e-3, "{r:?}");
        let r = read(&d, &pick.hit(&d, [0.3, 0.2, -2.0], [0.0, 0.0, 1.0]).unwrap());
        assert_eq!((r.surface.as_deref(), r.displayer), (Some("Cut"), Some(0)));
        // the section names nothing: the displayer is named instead
        let r = read(&d, &pick.hit(&d, [-2.0, 0.3, 0.2], [1.0, 0.0, 0.0]).unwrap());
        assert_eq!((r.surface.as_deref(), r.displayer), (None, Some(1)));
        assert!((r.value - 1.5).abs() < 1e-3, "{r:?}");
    }

    #[test]
    fn derived_parts_are_drawn_by_any_displayer() {
        use fluidcraft_case::scene::DerivedPart;
        use std::f64::consts::PI;
        let defs = vec![
            DerivedPart::new("Cut", PartShape::Plane { origin: [0.5, 0.5, 0.5], normal: [0.0, 0.0, 1.0], repeat: Default::default() }),
            DerivedPart::new("Ball", PartShape::Sphere { centre: [0.5, 0.5, 0.5], radius: 0.3 }),
            DerivedPart::new("Can", PartShape::Cylinder { from: [0.5, 0.5, 0.2], to: [0.5, 0.5, 0.8], radius: 0.2 }),
            DerivedPart::new("Crate", PartShape::Cuboid { min: [0.2, 0.2, 0.2], max: [0.8, 0.7, 0.6] }),
            DerivedPart::new("Probe line", PartShape::Line { from: [-0.5, 0.5, 0.5], to: [1.5, 0.5, 0.5], points: 0 }),
            DerivedPart::new("Probe", PartShape::Point { at: [0.5, 0.5, 0.5] }),
            DerivedPart::new("Hull", PartShape::Stl { path: "hull.stl".into(), scale: 1.0 }),
            DerivedPart::new("Vortex", PartShape::Isosurface { field: FieldRef::new("f"), value: 0.5, repeat: Default::default(), smooth_geometry: 0 }),
        ];
        let by_f = ColorBy::Field { field: FieldRef::new("f"), scale: ColorScaleSpec::default() };
        for set in [lattice_set([24, 24, 24], [0.0; 3], 1.0 / 24.0, |x| x[0], ux), poly_set([16, 16, 16], [0.0; 3], [1.0; 3], 0.2, |x| x[0], ux)] {
            let parts = Parts { defs: &defs, meshes: &[] };
            let names: Vec<String> = defs.iter().map(|d| d.name.clone()).collect();
            let scene = FieldScene { displayers: vec![Displayer::new("All", Shape::Surfaces { names: names.clone() }, by_f.clone())], outline: false, ..FieldScene::default() };
            let d = draw_with(&scene, &set, &set, &[], parts);
            assert_eq!(d.notes, vec!["The surface file of \"Hull\" could not be read".to_string()], "only the file is missing");
            let tris = d.primitives.iter().filter(|p| matches!(p, Primitive::Triangles(_))).count();
            let lines = d.primitives.iter().filter(|p| matches!(p, Primitive::Lines(_))).count();
            assert_eq!((tris, lines), (5, 2));
            // every vertex coloured by f = x
            for p in &d.primitives {
                if let Primitive::Triangles(t) = p {
                    assert_eq!(t.values.len(), t.positions.len());
                    let s = &d.scales[0];
                    for (x, v) in t.positions.iter().zip(&t.values) {
                        assert!((v - s.position(x[0] as f64)).abs() < 1e-3, "{x:?}");
                    }
                }
            }
            // the sphere has the sphere's area
            let one = |n: &str| {
                let sc = FieldScene { displayers: vec![Displayer::new(n, Shape::Surfaces { names: vec![n.into()] }, ColorBy::default())], outline: false, ..FieldScene::default() };
                let d = draw_with(&sc, &set, &set, &[], parts);
                let Primitive::Triangles(t) = &d.primitives[0] else { panic!() };
                Valued { prim: t.clone(), values: vec![] }.area()
            };
            let ball = one("Ball");
            assert!((ball - 4.0 * PI * 0.09).abs() < 0.03 * 4.0 * PI * 0.09, "ball area {ball}");
            let can = one("Can");
            let can_exact = 2.0 * PI * 0.2 * 0.6 + 2.0 * PI * 0.04;
            assert!((can - can_exact).abs() < 0.05 * can_exact, "cylinder area {can} vs {can_exact}");
            let crate_ = one("Crate");
            let crate_exact = 2.0 * (0.6 * 0.5 + 0.6 * 0.4 + 0.5 * 0.4);
            assert!((crate_ - crate_exact).abs() < 0.05 * crate_exact, "box area {crate_} vs {crate_exact}");
            // arrows on the sphere, streamlines seeded from the plane, surface streamlines on it
            let scene = FieldScene {
                displayers: vec![
                    Displayer::new(
                        "Arrows",
                        Shape::Vectors {
                            field: "Velocity".into(),
                            at: VectorSites::Surfaces { names: vec!["Ball".into()] },
                            scale: 0.0,
                            spacing: 0.0,
                            solid: false,
                            projected: false,
                            uniform: false,
                        },
                        by_f.clone(),
                    ),
                    Displayer::new(
                        "Streams",
                        Shape::Streamlines {
                            field: "Velocity".into(),
                            seeds: Seeds::Surfaces { names: vec!["Cut".into(), "Probe line".into()], count: 30 },
                            direction: StreamDirection::Forward,
                            max_length: 0.0,
                            step: 0.0,
                            max_steps: 0,
                        },
                        by_f.clone(),
                    ),
                    Displayer::new(
                        "Along",
                        Shape::SurfaceStreamlines { field: "Velocity".into(), on: vec!["Cut".into()], count: 20, direction: StreamDirection::Both, max_length: 0.0 },
                        by_f.clone(),
                    ),
                ],
                outline: false,
                ..FieldScene::default()
            };
            let d = draw_with(&scene, &set, &set, &[], parts);
            assert!(d.notes.is_empty(), "{:?}", d.notes);
            let Primitive::Lines(arrows) = &d.primitives[0] else { panic!() };
            assert!(arrows.strips.len() > 20);
            let Primitive::Lines(streams) = &d.primitives[1] else { panic!() };
            assert!(streams.strips.len() > 30, "30 from the plane and 200 from the line: {}", streams.strips.len());
            let Primitive::Lines(along) = &d.primitives[2] else { panic!() };
            assert!(along.strips.len() > 10 && along.positions.iter().all(|p| (p[2] - 0.5).abs() < 1e-5), "on the plane");
        }
    }

    /// Run once in release: `cargo test -p fluidcraft-post --release -- --ignored --nocapture speed`.
    /// A 200 × 100 × 100 lattice (2 million cells): a coloured section must take under 100 ms,
    /// a coloured isosurface under 1 s.
    #[test]
    #[ignore]
    fn speed_on_a_large_lattice() {
        use std::time::Instant;
        let centre = [1.0, 0.5, 0.5];
        let set = lattice_set([200, 100, 100], [0.0; 3], 0.01, |x| crate::geom::norm(crate::geom::sub(x, centre)), |x| [1.0 + x[0], x[1], -x[2]]);
        let f: Vec<Option<Vec<f64>>> = vec![Some(set.scalar(0, &FieldRef::new("f")).unwrap())];
        let ux: Vec<Option<Vec<f64>>> = vec![Some(set.scalar(0, &FieldRef::component("Velocity", Component::X)).unwrap())];
        // best of three, and the first (which also starts the thread pool)
        let time = |what: &str, run: &dyn Fn() -> usize| -> f64 {
            let mut ms = vec![];
            let mut n = 0;
            for _ in 0..3 {
                let t = Instant::now();
                n = run();
                ms.push(t.elapsed().as_secs_f64() * 1e3);
            }
            let best = ms.iter().cloned().fold(f64::INFINITY, f64::min);
            eprintln!("{what}: {n} triangles, {best:.1} ms (first run {:.1} ms)", ms[0]);
            best
        };
        let axis = time("section, normal z, coloured", &|| section::section(&set, centre, [0.0, 0.0, 1.0], Some(&ux), false).surface.triangles());
        let oblique = time("section, oblique, coloured, with cell edges", &|| section::section(&set, [1.0037, 0.5, 0.5], [1.0, 0.7, 0.4], Some(&ux), true).surface.triangles());
        let sphere = time("isosurface, sphere r = 0.35, coloured", &|| iso::isosurface(&set, &f, 0.35, Some(&ux)).triangles());
        let mut scene = FieldScene::with(mid_plane(FieldRef::component("Velocity", Component::X), RangeSpec::Auto));
        scene.displayers.push(Displayer::new(
            "Sphere",
            Shape::Isosurface { field: FieldRef::new("f"), value: 0.35 },
            ColorBy::Field { field: FieldRef::component("Velocity", Component::X), scale: ColorScaleSpec::default() },
        ));
        let whole = time("draw: both displayers, from the solution's fields", &|| {
            draw(&scene, &set, &set, &[]).primitives.iter().map(|p| if let Primitive::Triangles(t) = p { t.indices.len() / 3 } else { 0 }).sum()
        });
        assert!(axis < 100.0 && oblique < 100.0, "sections: {axis:.1} ms and {oblique:.1} ms");
        assert!(sphere < 1000.0 && whole < 1100.0, "isosurface: {sphere:.1} ms, drawing {whole:.1} ms");
    }

    #[test]
    fn a_model_draws_as_it_is_with_its_own_colours_where_it_is_placed() {
        let dir = std::env::temp_dir().join(format!("fc_model_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("m.mtl"), "newmtl Nose\nKd 1 0 0\nKe 3 0 0\n").unwrap();
        std::fs::write(dir.join("m.obj"), "mtllib m.mtl\nv 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 3 2\nusemtl Nose\nf 1 2 4\n").unwrap();
        let set = poly_set([2, 2, 2], [0.0; 3], [1.0; 3], 0.0, |x| x[0], ux);
        let placement = fluidcraft_case::scene::Placement { scale: 2.0, rotate: [0.0, 0.0, 90.0], translate: [10.0, 0.0, 0.0] };
        let mut model = Displayer::new("Team", Shape::Model { path: dir.join("m.obj"), placement }, ColorBy::Solid { rgb: [0.0, 0.0, 1.0] });
        model.opacity = 0.5;
        let missing = Displayer::new("Gone", Shape::Model { path: dir.join("none.obj"), placement: Default::default() }, ColorBy::default());
        let scene = FieldScene { displayers: vec![mid_plane(FieldRef::new("f"), RangeSpec::Auto), model, missing], outline: false, ..FieldScene::default() };
        let d = draw(&scene, &set, &set, &[]);
        assert_eq!(d.primitives.len(), 3, "the plane, then the model's faces without and with a material");
        assert_eq!(d.origins, vec![Some(0), Some(1), Some(1)]);
        let Primitive::Triangles(plain) = &d.primitives[1] else { panic!() };
        assert_eq!(plain.color, [0.0, 0.0, 1.0, 0.5], "faces without a material take the displayer's colour");
        assert!(plain.values.is_empty() && plain.scale.is_none());
        // (1, 0, 0) × 2, turned 90° about z, moved 10 along x: (10, 2, 0)
        assert!(plain.positions.iter().any(|p| (p[0] - 10.0).abs() < 1e-5 && (p[1] - 2.0).abs() < 1e-5));
        let Primitive::Triangles(nose) = &d.primitives[2] else { panic!() };
        assert_eq!(nose.color, [1.0, 0.0, 0.0, 0.5]);
        assert!(d.material(1).is_none() && d.material(2).is_some_and(|m| m.name == "Nose" && m.glows()));
        assert!(d.notes.iter().any(|n| n.starts_with("\"Gone\": cannot read")), "{:?}", d.notes);
        assert!(d.bounds.unwrap().1[0] >= 10.0 - 1e-5, "the model counts for the camera's framing");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
