// SPDX-License-Identifier: AGPL-3.0-or-later
//! The highlight: what is selected (in Studio's tree, or named to `scene.render`) shown over a
//! field scene in the pick colour. The triangles of the surfaces it covers are tinted
//! see-through, so the field's colours still show under the tint, and outlined bold where the
//! covered surfaces end. A surface is known by the name the drawing gives its triangles
//! ([`crate::prim::Source::surfaces`]): a surface of a part ("Hull/deck"), a side of the domain
//! ("domain/x-"), a part drawn whole (a lattice run's part, "Hull"), a derived part ("Plane 1")
//! or a surface of an imported mesh ("inlet").
//!
//! The tint lies exactly on the surface it covers: renderers draw a see-through triangle where it
//! is as near as what is there already, so it shows.

use crate::prim::{Drawing, LineSet, Primitive, TriSurface};
use fluidcraft_case::setup::surface_matches;
use std::collections::HashMap;

/// The pick colour (CAD-style pink), as Studio's 3D views highlight with it.
pub const PICK: [u8; 3] = [236, 64, 196];
/// How much of the pick colour the tint lays over a surface.
const TINT: f32 = 0.4;
/// Width of the outline, pixels.
const OUTLINE: f32 = 2.5;

/// What a highlight covers.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Highlighted {
    /// Surfaces as the setup names them: of the parts ("Hull/deck") and sides of the domain
    /// ("domain/x-"). `*` stands for any run of characters: "Hull/*" is every surface of part
    /// Hull, "*" every surface of every part; the sides of the domain only by names that start
    /// with "domain/" ("domain/*").
    pub surfaces: Vec<String>,
    /// What is drawn whole, by its name: derived parts, and a lattice run's part (which the
    /// patterns of `surfaces` do not cover, as its surfaces are not drawn apart).
    pub derived: Vec<String>,
}

impl Highlighted {
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty() && self.derived.is_empty()
    }

    /// Does it cover what a drawing names `name`? A name without a `/` (a derived part, a part
    /// drawn whole, a surface of an imported mesh) only by itself, never by a pattern: "*" is
    /// every surface of every part, not every derived part.
    pub fn covers(&self, name: &str) -> bool {
        if self.derived.iter().any(|d| d == name) {
            return true;
        }
        if !name.contains('/') {
            return self.surfaces.iter().any(|p| p == name);
        }
        let side = name.starts_with("domain/");
        self.surfaces.iter().any(|p| (!side || p.starts_with("domain/")) && surface_matches(p, name))
    }
}

fn rgb(c: [u8; 3]) -> [f32; 3] {
    c.map(|v| v as f32 / 255.0)
}

/// The highlight of `h` over drawing `d`, as primitives to draw after `d`'s own: per primitive
/// of `d` with covered triangles, those triangles tinted see-through in the pick colour, then one
/// set of lines along the edges where the covered triangles end. Empty when `h` covers nothing
/// `d` draws (a section or an isosurface has no named surfaces).
pub fn primitives(d: &Drawing, h: &Highlighted) -> Vec<Primitive> {
    let [r, g, b] = rgb(PICK);
    let mut out = vec![];
    let mut corners: Vec<[f32; 3]> = vec![];
    if h.is_empty() {
        return out;
    }
    for (i, p) in d.primitives.iter().enumerate() {
        let (Primitive::Triangles(t), Some(src)) = (p, d.sources.get(i)) else { continue };
        let n = t.indices.len() / 3;
        let normals = t.normals.len() == t.positions.len();
        let mut tint = TriSurface { color: [r, g, b, TINT], ..Default::default() };
        for (k, (first, name)) in src.surfaces.iter().enumerate() {
            if !h.covers(name) {
                continue;
            }
            let end = src.surfaces.get(k + 1).map_or(n, |(next, _)| (*next as usize).min(n));
            for tri in t.indices.as_chunks::<3>().0.iter().take(end).skip(*first as usize) {
                if tri.iter().any(|&v| v as usize >= t.positions.len()) {
                    continue;
                }
                for &v in tri {
                    tint.positions.push(t.positions[v as usize]);
                    corners.push(t.positions[v as usize]);
                    if normals {
                        tint.normals.push(t.normals[v as usize]);
                    }
                }
            }
        }
        if !tint.positions.is_empty() {
            tint.indices = (0..tint.positions.len() as u32).collect();
            out.push(Primitive::Triangles(tint));
        }
    }
    let (positions, strips) = outline(&corners);
    if !positions.is_empty() {
        out.push(Primitive::Lines(LineSet { positions, strips, values: vec![], scale: None, color: [r, g, b, 1.0], width: OUTLINE }));
    }
    out
}

/// The edges of triangles (three corners each in `corners`) that only one of them has: where the
/// surface they make ends. Corners are the same when their coordinates are. As line segments:
/// their ends, and polylines of two points each.
fn outline(corners: &[[f32; 3]]) -> (Vec<[f32; 3]>, Vec<u32>) {
    let mut ids: HashMap<[u32; 3], u32> = HashMap::with_capacity(corners.len() / 2);
    let mut points: Vec<[f32; 3]> = vec![];
    let mut id = |p: [f32; 3]| {
        // -0 and 0 are the same place
        *ids.entry(p.map(|v| (v + 0.0).to_bits())).or_insert_with(|| {
            points.push(p);
            points.len() as u32 - 1
        })
    };
    let mut edges: Vec<u64> = Vec::with_capacity(corners.len());
    for t in corners.as_chunks::<3>().0.iter() {
        let [a, b, c] = [id(t[0]), id(t[1]), id(t[2])];
        if a == b || b == c || c == a {
            continue;
        }
        edges.extend([(a, b), (b, c), (c, a)].map(|(x, y)| ((x.min(y) as u64) << 32) | x.max(y) as u64));
    }
    edges.sort_unstable();
    let (mut positions, mut strips) = (vec![], vec![0]);
    for run in edges.chunk_by(|x, y| x == y).filter(|run| run.len() == 1) {
        positions.extend([points[(run[0] >> 32) as usize], points[(run[0] & 0xffff_ffff) as usize]]);
        strips.push(positions.len() as u32);
    }
    if positions.is_empty() {
        strips.clear();
    }
    (positions, strips)
}

/// Draw the highlight of `h` over `d`; false when it covers nothing `d` draws.
pub fn add(d: &mut Drawing, h: &Highlighted) -> bool {
    let more = primitives(d, h);
    if more.is_empty() {
        return false;
    }
    // what the scene adds itself has no displayer
    if !d.origins.is_empty() {
        d.origins.resize(d.primitives.len(), None);
        d.origins.extend(more.iter().map(|_| None));
    }
    d.primitives.extend(more);
    true
}

/// The highlight of `h` over `d` as a drawing of its own, placed as `d` is (its bounds and
/// light), for a renderer that draws it over `d` (Studio's 3D view sends it to the graphics card
/// apart from `d`, so a new highlight leaves `d` where it is). None when it covers nothing.
pub fn overlay(d: &Drawing, h: &Highlighted) -> Option<Drawing> {
    let primitives = primitives(d, h);
    (!primitives.is_empty()).then(|| Drawing { primitives, bounds: d.bounds, lighting: d.lighting, ..Default::default() })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::prim::Source;

    /// Two unit squares side by side along X (each two triangles, sharing corners), named
    /// "Box/left" and "Box/right", and a derived part "Plane" in a primitive of its own.
    fn drawing() -> Drawing {
        let positions = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0]];
        let indices = vec![0, 1, 2, 0, 2, 3, 1, 4, 5, 1, 5, 2];
        let boxes = TriSurface { positions, indices, values: vec![0.5; 6], scale: Some(0), color: [1.0; 4], ..Default::default() };
        let plane = TriSurface { positions: vec![[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]], indices: vec![0, 1, 2], color: [1.0; 4], ..Default::default() };
        let sources =
            vec![Source { values: vec![], surfaces: vec![(0, "Box/left".into()), (2, "Box/right".into())] }, Source { values: vec![], surfaces: vec![(0, "Plane".into())] }];
        Drawing { primitives: vec![Primitive::Triangles(boxes), Primitive::Triangles(plane)], sources, origins: vec![Some(0), Some(1)], ..Default::default() }
    }

    fn tinted(p: &Primitive) -> &TriSurface {
        let Primitive::Triangles(t) = p else { panic!("not triangles: {p:?}") };
        t
    }

    fn sorted(mut e: Vec<[[f32; 3]; 2]>) -> Vec<[[f32; 3]; 2]> {
        for s in &mut e {
            if s[1] < s[0] {
                s.swap(0, 1);
            }
        }
        e.sort_by(|a, b| a.partial_cmp(b).unwrap());
        e
    }

    /// The segments of a line set, each from its smaller end, in order.
    fn edges(p: &Primitive) -> Vec<[[f32; 3]; 2]> {
        let Primitive::Lines(l) = p else { panic!("not lines: {p:?}") };
        assert_eq!(l.strips.len(), l.positions.len() / 2 + 1);
        sorted(l.positions.as_chunks::<2>().0.iter().map(|s| [s[0], s[1]]).collect())
    }

    #[test]
    fn a_highlight_tints_what_it_covers_and_outlines_where_that_ends() {
        let d = drawing();
        // one surface: its two triangles, see-through in the pick colour, and its four sides
        let h = Highlighted { surfaces: vec!["Box/left".into()], derived: vec![] };
        let p = primitives(&d, &h);
        assert_eq!(p.len(), 2, "{p:?}");
        let t = tinted(&p[0]);
        assert_eq!(t.positions, vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]]);
        assert_eq!((t.indices.len(), t.values.len(), t.scale), (6, 0, None));
        assert!(t.color[3] > 0.0 && t.color[3] < 1.0 && (t.color[0] - 236.0 / 255.0).abs() < 1e-6, "{:?}", t.color);
        let square =
            |x: f32| vec![[[x, 0.0, 0.0], [x + 1.0, 0.0, 0.0]], [[x, 0.0, 0.0], [x, 1.0, 0.0]], [[x, 1.0, 0.0], [x + 1.0, 1.0, 0.0]], [[x + 1.0, 0.0, 0.0], [x + 1.0, 1.0, 0.0]]];
        assert_eq!(edges(&p[1]), sorted(square(0.0)));
        // both: the side they share is inside, not outlined
        let h = Highlighted { surfaces: vec!["Box/*".into()], derived: vec![] };
        let p = primitives(&d, &h);
        assert_eq!(tinted(&p[0]).positions.len(), 12);
        let mut both = vec![[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]], [[0.0, 1.0, 0.0], [1.0, 1.0, 0.0]], [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]];
        both.extend([[[1.0, 1.0, 0.0], [2.0, 1.0, 0.0]], [[2.0, 0.0, 0.0], [2.0, 1.0, 0.0]]]);
        assert_eq!(edges(&p[1]), sorted(both));
        // a derived part by its name, apart from the surfaces
        let h = Highlighted { surfaces: vec![], derived: vec!["Plane".into()] };
        let p = primitives(&d, &h);
        assert_eq!((p.len(), tinted(&p[0]).positions.len(), edges(&p[1]).len()), (2, 3, 3));
        // nothing drawn: nothing added
        let mut d2 = d.clone();
        assert!(!add(&mut d2, &Highlighted { surfaces: vec!["Hull/*".into()], derived: vec![] }) && d2 == d);
        assert!(primitives(&d, &Highlighted::default()).is_empty());
        // added after the scene's own primitives, drawn by no displayer
        assert!(add(&mut d2, &Highlighted { surfaces: vec!["Box/right".into()], derived: vec![] }));
        assert_eq!((d2.primitives.len(), d2.origins), (4, vec![Some(0), Some(1), None, None]));
        let o = overlay(&d, &Highlighted { surfaces: vec!["*".into()], derived: vec![] }).unwrap();
        assert_eq!(o.primitives.len(), 2);
    }

    #[test]
    fn patterns_cover_the_surfaces_of_parts_and_names_what_is_drawn_whole() {
        let h = |s: &[&str]| Highlighted { surfaces: s.iter().map(|x| x.to_string()).collect(), derived: vec![] };
        assert!(h(&["Hull/*"]).covers("Hull/deck") && h(&["*"]).covers("Hull/deck") && !h(&["Keel/*"]).covers("Hull/deck"));
        assert!(h(&["domain/x-"]).covers("domain/x-") && !h(&["domain/x-"]).covers("domain/x+"));
        // every surface of every part is not the domain's sides
        assert!(!h(&["*"]).covers("domain/x-") && h(&["domain/*"]).covers("domain/z+"));
        // what is drawn whole only by its name: a derived part, a lattice run's part, a surface
        // of an imported mesh
        assert!(!h(&["*"]).covers("Plane 1") && !h(&["Hull/*"]).covers("Hull") && h(&["inlet"]).covers("inlet"));
        assert!(Highlighted { surfaces: vec![], derived: vec!["Plane 1".into(), "Hull".into()] }.covers("Hull"));
    }
}
