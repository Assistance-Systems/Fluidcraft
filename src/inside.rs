// SPDX-License-Identifier: AGPL-3.0-or-later
//! The fluid inside a case's parts: what a mesh of the flow through a pipe, a duct, a valve or a
//! tank is made from ([`inside`]).
//!
//! **Which side of a part is fluid.**
//!
//! * A part whose openings are closed with lids ([`crate::surfaceops::SurfaceOp::CloseOpenings`])
//!   is a solid with a hollow, or a sheet around one: the fluid is in its hollows. A closed part
//!   without lids beside it is a body the fluid flows around (the disc of a valve, a probe).
//! * When no part has lids, the parts are the fluid itself, as a CAD program extracts it: the fluid
//!   is inside them. A part within another one is a body in it.
//!
//! **Parts that meet.** Hollows that touch or overlap are one volume of fluid: a lid that faces
//! another hollow is a joint, which the flow passes, and one against the material of another part
//! is closed by it. The lids left are the openings, where the flow comes in and goes out.

use crate::geometry::{add, cross, dot, sub, V3};
use crate::parts::{Part, PartSource, Side};
use fluidcraft_case::setup::{Boundary, BoundaryKind};
use fluidcraft_mesh::geom::area_and_rim;
use fluidcraft_mesh::search::SurfaceIndex;
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

/// How far past a lid the space behind it is looked up, as a share of the lid's width: parts that
/// meet may leave a gap this wide.
const BEHIND: f64 = 0.02;

/// What a surface of the fluid is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// A wall: of a hollow, of a body in the fluid, or the skin of a part that is the fluid.
    Wall,
    /// The outside of a part with hollows, which is a wall only where another part's fluid meets it.
    Outside,
    /// A lid the flow comes in or goes out through.
    Opening,
    /// A lid with another part behind it: the flow goes on into its hollow, or its material closes it.
    Joint,
}

/// One surface that bounds the fluid, its triangles wound with their normals into the fluid.
#[derive(Clone, Debug)]
pub struct Piece {
    /// The surface's name, `Part/Surface`. Pieces of one surface have the same name: the bore and
    /// the outside of a pipe drawn as one surface.
    pub name: String,
    pub tris: Vec<[V3; 3]>,
    pub role: Role,
    /// m².
    pub area: f64,
    /// The length of the edges only one of its triangles has, m.
    pub rim: f64,
}

/// The fluid inside the parts.
#[derive(Clone, Debug, Default)]
pub struct Inside {
    /// The walls first, those of one name together.
    pub pieces: Vec<Piece>,
    /// The volumes of fluid, each the pieces that close it. They may touch and overlap.
    pub volumes: Vec<Vec<usize>>,
    /// The solids in and around the fluid, each the pieces that close it.
    pub solids: Vec<Vec<usize>>,
    /// The volume of the fluid, m³: that of its volumes less the bodies in them. What volumes share
    /// counts twice, and so does a body's part outside them.
    pub volume: f64,
    /// Whether the parts are the fluid itself. Any of their surfaces can then be where the flow
    /// comes in or goes out, as you name it; in the hollows of a part only its lids can.
    pub of_fluid: bool,
    /// The parts that are sheets around the fluid, without a thickness.
    pub sheets: Vec<String>,
}

/// Where the flow comes in or goes out.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct Opening {
    /// The surface, `Part/Opening 1`.
    pub name: String,
    /// The middle of it, m.
    pub centre: V3,
    /// Unit normal out of the fluid.
    pub normal: V3,
    /// m².
    pub area: f64,
    /// Its hydraulic diameter, four times the area over the length of its rim, m: the diameter of
    /// a round opening.
    pub diameter: f64,
}

impl Inside {
    /// The openings, from low x to high x, then y, then z: one for each surface with a lid that
    /// the flow crosses.
    pub fn openings(&self) -> Vec<Opening> {
        self.openings_of(|p| p.role == Role::Opening)
    }

    /// The pieces `open` picks as openings, in the same order, one for each surface: where parts are
    /// the fluid itself, any of their surfaces can be one.
    pub fn openings_of(&self, open: impl Fn(&Piece) -> bool) -> Vec<Opening> {
        let mut out: Vec<Opening> = vec![];
        for p in self.pieces.iter().filter(|p| open(p)) {
            let (centre, out_of, _) = middle(&p.tris);
            let (area, rim) = (p.area, p.rim);
            match out.iter_mut().find(|o| o.name == p.name) {
                // lids of two hollows on one surface
                Some(o) => {
                    o.centre = scale(add(scale(o.centre, o.area), scale(centre, area)), 1.0 / (o.area + area));
                    o.diameter = 4.0 * (o.area + area) / (4.0 * o.area / o.diameter + rim);
                    o.area += area;
                }
                None => out.push(Opening { name: p.name.clone(), centre, normal: scale(out_of, -1.0), area, diameter: 4.0 * area / rim }),
            }
        }
        let (lo, hi) = self.bounds();
        let step = 1e-6 * dot(sub(hi, lo), sub(hi, lo)).sqrt().max(1e-12);
        out.sort_by_key(|o| o.centre.map(|x| (x / step).round() as i64));
        out
    }

    /// The box around the volumes of fluid, m.
    pub fn bounds(&self) -> (V3, V3) {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for v in self.volumes.iter().flatten().flat_map(|&k| self.pieces[k].tris.iter().flatten()) {
            for a in 0..3 {
                lo[a] = lo[a].min(v[a]);
                hi[a] = hi[a].max(v[a]);
            }
        }
        (lo, hi)
    }

    /// Whether part `part` is the fluid itself, not a solid in or around it.
    pub fn is_fluid(&self, part: &str) -> bool {
        self.of_fluid && self.volumes.iter().flatten().any(|&k| self.pieces[k].name.strip_prefix(part).is_some_and(|s| s.starts_with('/')))
    }

    /// How many bodies stand in the fluid.
    pub fn bodies(&self) -> usize {
        self.solids.iter().filter(|s| self.is_body(s)).count()
    }

    /// Whether the solid of the pieces `v` stands in the fluid, with all of its surface.
    pub fn is_body(&self, v: &[usize]) -> bool {
        v.iter().all(|&k| self.pieces[k].role == Role::Wall)
    }

    /// The volume the pieces `v` close together, m³.
    fn closed_by(&self, v: &[usize]) -> f64 {
        v.iter().map(|&k| crate::parts::volume(&self.pieces[k].tris)).sum::<f64>().abs()
    }
}

/// The area-weighted middle of the triangles, the unit vector their normals point along together,
/// and their area.
fn middle(tris: &[[V3; 3]]) -> (V3, V3, f64) {
    let (mut centre, mut normal, mut area) = ([0.0; 3], [0.0; 3], 0.0);
    for t in tris {
        let n = scale(cross(sub(t[1], t[0]), sub(t[2], t[0])), 0.5);
        let a = dot(n, n).sqrt();
        centre = add(centre, scale(add(t[0], add(t[1], t[2])), a / 3.0));
        normal = add(normal, n);
        area += a;
    }
    let l = dot(normal, normal).sqrt();
    (scale(centre, if area > 0.0 { 1.0 / area } else { 0.0 }), scale(normal, if l > 0.0 { 1.0 / l } else { 0.0 }), area)
}

fn scale(a: V3, k: f64) -> V3 {
    a.map(|x| x * k)
}

/// The triangle wound the other way round.
fn back(t: &[V3; 3]) -> [V3; 3] {
    [t[0], t[2], t[1]]
}

/// Whether most of `tris` (nine of them, spread over the list) lie in the closed surface `s`.
fn lies_in(tris: &[[V3; 3]], s: &SurfaceIndex) -> bool {
    let picked: Vec<&[V3; 3]> = tris.iter().step_by(tris.len().div_ceil(9).max(1)).collect();
    2 * picked.iter().filter(|t| s.inside(scale(add(t[0], add(t[1], t[2])), 1.0 / 3.0))).count() > picked.len()
}

/// What was worked out last, by [`key`]: the setup follows the parts at every command.
type Kept = (String, Result<Arc<Inside>, String>);
static LAST: OnceLock<Mutex<Vec<Kept>>> = OnceLock::new();
/// How many of them are kept: a case and the same case before its last change, for two cases.
const KEEP: usize = 4;

/// The parts, their files as last changed and where they are placed.
fn key(parts: &[Part], base: &Path) -> String {
    parts.iter().map(|p| format!("{}|{:?}\n", p.names_key(base), p.placement)).collect()
}

/// The fluid inside `parts` (relative paths are taken from `base`), or why there is none.
/// Remembered until the parts or their files change. While a study is planned
/// ([`crate::parts::planning`]) nothing is made: only what is remembered is given.
pub fn inside(parts: &[Part], base: &Path) -> Result<Arc<Inside>, String> {
    let key = key(parts, base);
    let kept = LAST.get_or_init(Default::default);
    if let Some(r) = kept.lock().ok().and_then(|l| l.iter().find(|(k, _)| *k == key).map(|(_, r)| r.clone())) {
        return r;
    }
    if crate::parts::is_planning() {
        return Err("the parts are not made while a study is planned".into());
    }
    let made = work_out(parts, base).map(Arc::new);
    if let Ok(mut l) = kept.lock() {
        l.truncate(KEEP - 1);
        l.insert(0, (key, made.clone()));
    }
    made
}

/// Whether the fluid inside `part` is in its hollows, so that its openings need lids: it has an
/// opening, or a closed hollow that takes up most of it (a tank's; the void a body leaves in a
/// volume of fluid is small), and none of its surfaces is named as an inlet, an outlet or a plane
/// of symmetry, which only a part that is the fluid itself has.
pub fn wants_lids(part: &Part, base: &Path) -> Result<bool, String> {
    let closed = part.surface_ops.iter().any(|o| matches!(o, crate::surfaceops::SurfaceOp::CloseOpenings { .. }));
    if closed || matches!(part.source, PartSource::Buildings { .. }) {
        return Ok(false);
    }
    let s = part.whole(base)?;
    let own = |g: &str| g.strip_prefix(&part.name).and_then(|g| g.strip_prefix('/')).unwrap_or(g).to_string();
    if s.groups.iter().any(|g| !matches!(Boundary::for_mesh_surface(&own(g), "", 1.0).kind, BoundaryKind::Wall { .. })) {
        return Ok(false);
    }
    let found = fluidcraft_mesh::hollow::find(&s.tris);
    let Some(largest) = found.hollows.first() else { return Ok(false) };
    let hollow: f64 = found.hollows.iter().map(|h| h.volume).sum();
    Ok(!largest.openings.is_empty() || hollow > crate::parts::volume(&s.tris).abs())
}

/// The most triangles [`has_hollow`] looks for a hollow among: more take longer than a menu may.
const AT_ONCE: usize = 60_000;

/// Whether `part` has a hollow that lids can close, for a menu that offers them; `tris` are its
/// triangles in any place. Remembered until the part or its file changes. None when it is not known:
/// the part has more than [`AT_ONCE`] triangles, or `tris` gives none.
pub fn has_hollow(part: &Part, base: &Path, tris: impl FnOnce() -> Vec<[V3; 3]>) -> Option<bool> {
    static SEEN: OnceLock<Mutex<std::collections::HashMap<String, Option<bool>>>> = OnceLock::new();
    let key = part.names_key(base);
    let seen = SEEN.get_or_init(Default::default);
    if let Some(known) = seen.lock().ok().and_then(|s| s.get(&key).copied()) {
        return known;
    }
    let tris = tris();
    if tris.is_empty() {
        return None;
    }
    let has = (tris.len() <= AT_ONCE).then(|| !fluidcraft_mesh::hollow::find(&tris).hollows.is_empty());
    if let Ok(mut s) = seen.lock() {
        if s.len() > 256 {
            s.clear();
        }
        s.insert(key, has);
    }
    has
}

/// The surfaces that enclose the material of `part`: all of them but the lids on its openings. What a
/// solid that conducts heat is meshed from when the fluid is inside the parts.
pub fn material(part: &Part, base: &Path) -> Result<Vec<(String, Vec<[V3; 3]>)>, String> {
    let s = part.whole(base)?;
    let mut of: Vec<Vec<[V3; 3]>> = vec![vec![]; s.groups.len()];
    for (t, g) in s.tri_group.iter().enumerate().filter(|(t, _)| !matches!(s.sides.get(*t), Some(Side::Lid(_)))) {
        of[*g as usize].push(s.tris[t]);
    }
    let own: Vec<_> = s.groups.into_iter().zip(of).filter(|(_, t)| !t.is_empty()).collect();
    if crate::surfaceops::closure(&own.iter().flat_map(|(_, t)| t.iter().copied()).collect::<Vec<_>>()).open_edges > 0 {
        return Err(no_thickness(&part.name));
    }
    Ok(own)
}

/// Why heat cannot be conducted in a part that is a sheet.
pub fn no_thickness(part: &str) -> String {
    format!("part \"{part}\" is a sheet without a thickness: give its wall one as a thin wall on its surfaces instead")
}

/// One part, made.
struct Made<'a> {
    part: &'a Part,
    surface: crate::parts::Surface,
    /// Whether its walls enclose a solid (no free edges, its lids aside).
    closed: bool,
}

impl Made<'_> {
    fn has_hollows(&self) -> bool {
        !self.surface.sides.is_empty()
    }
}

fn work_out(parts: &[Part], base: &Path) -> Result<Inside, String> {
    if parts.is_empty() {
        return Err("the case has no parts for the fluid to be inside".into());
    }
    if let Some(p) = parts.iter().find(|p| matches!(p.source, PartSource::Buildings { .. })) {
        return Err(format!("part \"{}\" is buildings from map data, which the flow goes around: the fluid cannot be inside them", p.name));
    }
    let mut made = Vec::with_capacity(parts.len());
    for part in parts {
        let surface = part.whole(base)?;
        let own: Vec<[V3; 3]> = match surface.sides.is_empty() {
            true => surface.tris.clone(),
            false => surface.tris.iter().zip(&surface.sides).filter(|(_, s)| !matches!(s, Side::Lid(_))).map(|(t, _)| *t).collect(),
        };
        let closed = crate::surfaceops::closure(&own).open_edges == 0;
        if surface.sides.is_empty() && !closed {
            return Err(format!("part \"{}\" is open: put lids on its openings first (part.surface.close_openings), or import the closed volume of the fluid", part.name));
        }
        made.push(Made { part, surface, closed });
    }
    let mut out = Inside::default();
    if made.iter().any(Made::has_hollows) {
        hollows(&made, &mut out);
    } else {
        fluid_parts(&made, &mut out)?;
        out.of_fluid = true;
    }
    joints(&mut out);
    in_order(&mut out);
    for p in &mut out.pieces {
        (p.area, p.rim) = area_and_rim(&p.tris);
    }
    out.sheets = made.iter().filter(|m| !m.closed).map(|m| m.part.name.clone()).collect();
    let bodies: f64 = out.solids.iter().filter(|s| out.is_body(s)).map(|s| out.closed_by(s)).sum();
    out.volume = (out.volumes.iter().map(|v| out.closed_by(v)).sum::<f64>() - bodies).max(0.0);
    Ok(out)
}

/// The triangles of `m` that `keep` picks, one piece for each surface, and the pieces' numbers.
fn pieces(out: &mut Inside, m: &Made, role: Role, keep: impl Fn(usize) -> Option<[V3; 3]>) -> Vec<usize> {
    let s = &m.surface;
    let mut of: Vec<Vec<[V3; 3]>> = vec![vec![]; s.groups.len()];
    for (t, g) in s.tri_group.iter().enumerate() {
        of[*g as usize].extend(keep(t));
    }
    let first = out.pieces.len();
    out.pieces.extend(s.groups.iter().zip(of).filter(|(_, t)| !t.is_empty()).map(|(name, tris)| Piece { name: name.clone(), tris, role, area: 0.0, rim: 0.0 }));
    (first..out.pieces.len()).collect()
}

/// The parts are solids and sheets around the fluid, or bodies in it.
fn hollows(made: &[Made], out: &mut Inside) {
    for m in made {
        let s = &m.surface;
        if !m.has_hollows() {
            let outward = crate::parts::volume(&s.tris) > 0.0;
            let own = pieces(out, m, Role::Wall, |t| Some(if outward { s.tris[t] } else { back(&s.tris[t]) }));
            out.solids.push(own);
            continue;
        }
        let mut material = vec![];
        for n in 0..s.hollows() {
            let walls = pieces(out, m, Role::Wall, |t| match s.sides[t] {
                Side::Hollow(k) if k == n => Some(s.tris[t]),
                Side::Sheet(k) if k == n => Some(back(&s.tris[t])),
                _ => None,
            });
            let lids = pieces(out, m, Role::Opening, |t| (s.sides[t] == Side::Lid(n)).then(|| back(&s.tris[t])));
            material.extend(&walls);
            out.volumes.push([walls, lids].concat());
        }
        // its material matters where another part's fluid meets it
        if made.len() > 1 && m.closed {
            material.extend(pieces(out, m, Role::Outside, |t| (s.sides[t] == Side::Outside).then(|| s.tris[t])));
            out.solids.push(material);
        }
    }
}

/// The parts are the fluid itself, and those within others bodies in it.
fn fluid_parts(made: &[Made], out: &mut Inside) -> Result<(), String> {
    let index: Vec<SurfaceIndex> = made.iter().map(|m| SurfaceIndex::from_triangles(m.surface.tris.clone(), None)).collect();
    for (i, m) in made.iter().enumerate() {
        let within = index.iter().enumerate().any(|(k, s)| k != i && lies_in(&m.surface.tris, s) && !lies_in(&made[k].surface.tris, &index[i]));
        let volume = crate::parts::volume(&m.surface.tris);
        if volume.abs() <= 0.0 {
            return Err(format!("part \"{}\" encloses no volume", m.part.name));
        }
        // a body's normals point out of it, those of the fluid into it
        let turn = (volume > 0.0) != within;
        let own = pieces(out, m, Role::Wall, |t| Some(if turn { back(&m.surface.tris[t]) } else { m.surface.tris[t] }));
        if within {
            out.solids.push(own);
        } else {
            out.volumes.push(own);
        }
    }
    Ok(())
}

/// Tell the lids with another part behind them from the openings.
fn joints(out: &mut Inside) {
    let index = |own: &Vec<usize>, out: &Inside| SurfaceIndex::from_triangles(own.iter().flat_map(|&k| out.pieces[k].tris.iter().copied()).collect(), None);
    if out.volumes.len() + out.solids.len() < 2 {
        return;
    }
    let volumes: Vec<SurfaceIndex> = out.volumes.iter().map(|v| index(v, out)).collect();
    let solids: Vec<SurfaceIndex> = out.solids.iter().map(|v| index(v, out)).collect();
    for k in 0..out.pieces.len() {
        if out.pieces[k].role != Role::Opening {
            continue;
        }
        let area = middle(&out.pieces[k].tris).2;
        let behind = BEHIND * area.sqrt();
        let blocked = |t: &[V3; 3]| {
            let (centre, into, _) = middle(std::slice::from_ref(t));
            let p = sub(centre, scale(into, behind));
            out.volumes.iter().zip(&volumes).any(|(v, s)| !v.contains(&k) && s.inside(p)) || solids.iter().any(|s| s.inside(p))
        };
        let (closed, free): (Vec<[V3; 3]>, Vec<[V3; 3]>) = out.pieces[k].tris.iter().partition(|t| blocked(t));
        if free.is_empty() {
            out.pieces[k].role = Role::Joint;
        } else if !closed.is_empty() && middle(&closed).2 > 0.01 * area {
            // a surface with the lids of several openings, some of them joints
            let n = out.pieces.len();
            out.pieces[k].tris = free;
            let name = out.pieces[k].name.clone();
            out.pieces.push(Piece { name, tris: closed, role: Role::Joint, area: 0.0, rim: 0.0 });
            for v in out.volumes.iter_mut().filter(|v| v.contains(&k)) {
                v.push(n);
            }
        }
    }
}

/// Put the walls before the lids, and the pieces of one name together.
fn in_order(out: &mut Inside) {
    let lid = |p: &Piece| matches!(p.role, Role::Opening | Role::Joint);
    // the names as they come, those with a wall in them first
    let mut names: Vec<(bool, &str)> = vec![];
    for p in &out.pieces {
        match names.iter_mut().find(|(_, n)| *n == p.name) {
            Some((all, _)) => *all &= lid(p),
            None => names.push((lid(p), &p.name)),
        }
    }
    names.sort_by_key(|(lid, _)| *lid);
    let mut order: Vec<usize> = (0..out.pieces.len()).collect();
    order.sort_by_key(|&k| (names.iter().position(|(_, n)| *n == out.pieces[k].name), lid(&out.pieces[k])));
    let mut to = vec![0; order.len()];
    for (new, &old) in order.iter().enumerate() {
        to[old] = new;
    }
    let mut old: Vec<Option<Piece>> = std::mem::take(&mut out.pieces).into_iter().map(Some).collect();
    out.pieces = order.iter().filter_map(|&k| old[k].take()).collect();
    for v in out.volumes.iter_mut().chain(&mut out.solids) {
        v.iter_mut().for_each(|k| *k = to[*k]);
        v.sort_unstable();
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::parts::{auto_feature_angle, Axis, LengthUnit, Placement};
    use crate::surfaceops::SurfaceOp;
    use std::f64::consts::PI;
    use std::path::PathBuf;

    pub(crate) fn folder(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fluidcraft-inside-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// A pipe along x from 0 to `length` with the bore radius `bore` in a wall out to `outer`
    /// (32 sides), wound out of its material.
    pub(crate) fn pipe(length: f64, outer: f64, bore: f64) -> Vec<[V3; 3]> {
        let at = |x: f64, r: f64, k: usize| {
            let a = 2.0 * PI * (k % 32) as f64 / 32.0;
            [x, r * a.cos(), r * a.sin()]
        };
        let ring = [(0.0, bore), (length, bore), (length, outer), (0.0, outer)];
        (0..4)
            .flat_map(|i| {
                let (p, q) = (ring[i], ring[(i + 1) % 4]);
                (0..32).flat_map(move |k| {
                    let (a, b, c, d) = (at(p.0, p.1, k), at(q.0, q.1, k), at(q.0, q.1, k + 1), at(p.0, p.1, k + 1));
                    [[a, c, b], [a, d, c]]
                })
            })
            .collect()
    }

    fn circle(r: f64) -> f64 {
        16.0 * r * r * (2.0 * PI / 32.0).sin()
    }

    pub(crate) fn part(name: &str, source: PartSource) -> Part {
        Part { name: name.into(), source, placement: Placement::default(), surface_ops: vec![], feature_angle: auto_feature_angle() }
    }

    /// The triangles as an STL part whose openings are closed.
    pub(crate) fn closed(dir: &Path, name: &str, tris: &[[V3; 3]]) -> Part {
        crate::stl::write_stl(&dir.join(format!("{name}.stl")), tris).unwrap();
        let mut p = part(name, PartSource::Discrete { file: format!("{name}.stl").into(), unit: LengthUnit::M, solid: None });
        p.surface_ops.push(SurfaceOp::CloseOpenings { name: "Opening".into() });
        p
    }

    pub(crate) fn at(mut p: Part, x: f64) -> Part {
        p.placement.translate[0] = x;
        p
    }

    /// The volume the pieces of `v` close, with their normals into it.
    fn volume_of(i: &Inside, v: &[usize]) -> f64 {
        -crate::parts::volume(&v.iter().flat_map(|&k| i.pieces[k].tris.iter().copied()).collect::<Vec<_>>())
    }

    /// The area of the walls, m².
    fn wall_area(i: &Inside) -> f64 {
        i.pieces.iter().filter(|p| p.role == Role::Wall).map(|p| p.area).sum()
    }

    #[test]
    fn lids_close_a_pipe_for_the_flow_in_it_and_around_it() {
        let d = folder("pipe");
        let p = closed(&d, "Pipe", &pipe(1.0, 0.06, 0.05));
        assert_eq!(p.surface_names(&d).unwrap(), ["Surface", "Opening 1", "Opening 2"]);
        // around: a rod, whose surfaces keep their names
        let around = p.surface(&d).unwrap();
        assert!((crate::parts::volume(&around.tris) / circle(0.06) - 1.0).abs() < 1e-6 && around.sides.is_empty());
        assert_eq!((around.groups.len(), crate::surfaceops::closure(&around.tris).open_edges), (3, 0));
        // inside: the bore, with an opening at each end
        let i = inside(std::slice::from_ref(&p), &d).unwrap();
        assert_eq!((i.volumes.len(), i.solids.len(), i.pieces.len()), (1, 0, 3));
        assert!((i.volume / circle(0.05) - 1.0).abs() < 1e-6 && (volume_of(&i, &i.volumes[0]) / i.volume - 1.0).abs() < 1e-9);
        let o = i.openings();
        assert_eq!(o.iter().map(|o| o.name.as_str()).collect::<Vec<_>>(), ["Pipe/Opening 1", "Pipe/Opening 2"]);
        assert!(o.iter().zip([-1.0, 1.0]).all(|(o, x)| (o.normal[0] - x).abs() < 1e-6 && (o.area / circle(0.05) - 1.0).abs() < 1e-6), "{o:?}");
        assert!((wall_area(&i) / (32.0 * 2.0 * 0.05 * (PI / 32.0).sin()) - 1.0).abs() < 1e-6);
        // closed twice is an error of the operation, which a part made again leaves out
        let mut s = p.whole(&d).unwrap();
        assert!(SurfaceOp::CloseOpenings { name: "Lid".into() }.apply("Pipe/", &mut s).unwrap_err().contains("closed already"));
    }

    /// To the lattice Boltzmann solver, which asks of each cell whether it is inside the part, a part with lids is as solid
    /// as the same part without a hollow, and so is a tank with nothing to close.
    #[test]
    fn the_lattice_sees_a_part_with_lids_as_solid() {
        use crate::geometry::{Grid, Shape};
        let d = folder("solid");
        let block = |name: &str, size: f64| part(name, PartSource::Box { size: [size; 3] });
        let tank = {
            let inner = block("Inner", 0.8).surface(&d).unwrap().tris;
            [block("Outer", 1.0).surface(&d).unwrap().tris, inner.iter().map(|t| [t[0], t[2], t[1]]).collect()].concat()
        };
        let grid = Grid::new([24, 24, 24], [-0.59, -0.61, -0.6], 0.05);
        let cells = |p: Vec<Part>| {
            let mut c = crate::parts::surface(&p, &d).unwrap().mesh().voxelize(&grid);
            c.sort_unstable();
            c
        };
        // a hoop is mostly opening: without its lids in the count there is nothing in the middle of it
        let rod = |bore: f64| pipe(0.2, 0.5, bore);
        crate::stl::write_stl(&d.join("Rod.stl"), &rod(0.0)).unwrap();
        let full = part("Rod", PartSource::Discrete { file: d.join("Rod.stl"), unit: LengthUnit::M, solid: None });
        for (what, hollow, solid) in [("tank", closed(&d, "Tank", &tank), block("Block", 1.0)), ("hoop", closed(&d, "Hoop", &rod(0.45)), full)] {
            let want = cells(vec![solid]);
            assert!(want.len() > 300 && cells(vec![hollow.clone()]) == want, "{what}");
            // with a part before it and one after it, each of which keeps its own triangles
            let (before, after) = (at(block("Before", 0.1), -0.55), at(block("After", 0.1), 0.55));
            let mut all = [want, cells(vec![before.clone()]), cells(vec![after.clone()])].concat();
            all.sort_unstable();
            all.dedup();
            assert!(cells(vec![before, hollow, after]) == all, "{what} among others");
        }
    }

    #[test]
    fn a_part_without_lids_is_the_fluid_and_one_in_it_a_body() {
        let duct = part("Duct", PartSource::Box { size: [2.0, 1.0, 1.0] });
        let ball = part("Ball", PartSource::Sphere { radius: 0.1 });
        let i = inside(&[ball, duct], Path::new(".")).unwrap();
        assert_eq!((i.volumes.len(), i.solids.len(), i.openings().len()), (1, 1, 0));
        assert_eq!(i.volumes[0].len(), 6, "its six sides");
        assert!((volume_of(&i, &i.volumes[0]) - 2.0).abs() < 1e-12);
        assert!(volume_of(&i, &i.solids[0]) < 0.0, "the ball's normals point into the fluid");
        // its walls are the duct's sides and the ball, and the ball takes its room
        let ball: f64 = i.solids[0].iter().map(|&k| i.pieces[k].area).sum();
        assert!((ball / (4.0 * PI * 0.01) - 1.0).abs() < 0.02 && (wall_area(&i) - 10.0 - ball).abs() < 1e-12);
        assert!(((2.0 - i.volume) / (4.0 / 3.0 * PI * 1e-3) - 1.0).abs() < 0.03, "{}", i.volume);
        // a surface that is open has no inside
        let d = folder("open");
        let p = closed(&d, "Sheet", &pipe(1.0, 0.06, 0.05)[..64]);
        let e = inside(&[Part { surface_ops: vec![], ..p.clone() }], &d).unwrap_err();
        assert!(e.contains("part.surface.close_openings"), "{e}");
        let i = inside(&[p], &d).unwrap();
        assert!((i.volume / circle(0.05) - 1.0).abs() < 1e-6 && (volume_of(&i, &i.volumes[0]) / i.volume - 1.0).abs() < 1e-9);
    }

    #[test]
    fn where_parts_meet_the_flow_goes_on() {
        let d = folder("joint");
        // a wide pipe, a narrow one on its end, and a cap on the far end of that
        let wide = closed(&d, "Wide", &pipe(1.0, 0.08, 0.06));
        let narrow = at(closed(&d, "Narrow", &pipe(0.5, 0.08, 0.03)), 1.0);
        let i = inside(&[wide.clone(), narrow.clone()], &d).unwrap();
        assert_eq!((i.volumes.len(), i.solids.len()), (2, 2));
        assert_eq!(i.openings().iter().map(|o| o.name.as_str()).collect::<Vec<_>>(), ["Wide/Opening 1", "Narrow/Opening 2"]);
        let joints: Vec<&str> = i.pieces.iter().filter(|p| p.role == Role::Joint).map(|p| p.name.as_str()).collect();
        assert_eq!(joints, ["Wide/Opening 2", "Narrow/Opening 1"]);
        // the walls come first, the bore and the outside of a pipe together
        let names: Vec<(&str, Role)> = i.pieces.iter().take(4).map(|p| (p.name.as_str(), p.role)).collect();
        assert_eq!(names, [("Wide/Surface", Role::Wall), ("Wide/Surface", Role::Outside), ("Narrow/Surface", Role::Wall), ("Narrow/Surface", Role::Outside)]);
        // the solids are the pipes' material
        assert!((-volume_of(&i, &i.solids[0]) / (circle(0.08) - circle(0.06)) - 1.0).abs() < 1e-6);
        let cap = at(part("Cap", PartSource::Cylinder { radius: 0.08, length: 0.1, axis: Axis::X }), 1.55);
        let i = inside(&[wide, narrow, cap], &d).unwrap();
        assert_eq!(i.openings().iter().map(|o| o.name.as_str()).collect::<Vec<_>>(), ["Wide/Opening 1"], "the cap closes the end");
        assert_eq!(i.solids.len(), 3);
    }

    #[test]
    fn one_surface_with_two_lids_is_a_joint_only_where_parts_meet() {
        let d = folder("combined");
        let mut a = closed(&d, "A", &pipe(1.0, 0.06, 0.05));
        a.surface_ops.push(SurfaceOp::Combine { surfaces: vec!["Opening 1".into(), "Opening 2".into()], into: "Ends".into() });
        let i = inside(std::slice::from_ref(&a), &d).unwrap();
        let o = i.openings();
        assert_eq!((o.len(), o[0].name.as_str()), (1, "A/Ends"));
        assert!((o[0].area / circle(0.05) - 2.0).abs() < 1e-6 && (o[0].centre[0] - 0.5).abs() < 1e-9);
        let b = at(closed(&d, "B", &pipe(1.0, 0.06, 0.05)), 1.0);
        let i = inside(&[a, b], &d).unwrap();
        let o = i.openings();
        assert_eq!(o.iter().map(|o| o.name.as_str()).collect::<Vec<_>>(), ["A/Ends", "B/Opening 2"]);
        assert!((o[0].area / circle(0.05) - 1.0).abs() < 1e-6 && o[0].centre[0].abs() < 1e-9 && o[0].normal[0] < -0.999);
        assert!((volume_of(&i, &i.volumes[0]) / circle(0.05) - 1.0).abs() < 1e-6, "the volume is closed still");
    }
}
