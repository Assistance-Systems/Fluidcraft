// SPDX-License-Identifier: AGPL-3.0-or-later
//! Pick: what a node of the tree is in the 3D views, and which node a click in a view picks.
//!
//! The node selected in the tree is highlighted in the geometry scene, in the pick colour
//! ([`crate::viewport::PICK`]): [`of_node`] says what it covers ([`Highlight`]): a boundary's
//! surfaces of the parts and sides of the domain, a part's surfaces, a region's domain with the
//! part surfaces its boundaries take, a derived part's shape, and the surfaces of a report, a
//! body, a physics zone, a periodic pair, a mesh interface or a surface control. [`derived_shape`] makes a
//! derived part into what the geometry scene draws of it (it has no solution to cut). Field
//! scenes show the same highlight over their pictures ([`Highlight::in_field_scenes`]).

use crate::setuptree::SetupNode;
use crate::tree::NodeId;
use fluidcraft::case::{Case, Kind, Report, ReportKind};
use fluidcraft_case::scene::PartShape;
use fluidcraft_case::setup::{surface_matches, DOMAIN_SURFACES};

type V3 = [f32; 3];

/// What a tree node covers in the 3D views.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Highlight {
    /// Surfaces of the parts as the setup names them ("Hull/deck"); `*` stands for any run of
    /// characters, so "Hull/*" is every surface of part Hull and "*" every surface of every part.
    pub surfaces: Vec<String>,
    /// Sides of the domain: bit `2 · axis + side` (−X 1, +X 2, −Y 4, +Y 8, −Z 16, +Z 32).
    pub sides: u8,
    /// The whole domain (a region): its edges.
    pub domain: bool,
    /// Derived parts, by name.
    pub derived: Vec<String>,
}

impl Highlight {
    /// What a list of boundary surfaces covers: the sides of the domain among them
    /// ("domain/x-", …) and the surfaces of the parts ("Part/surface").
    pub fn of_surfaces(surfaces: &[String]) -> Highlight {
        let mut h = Highlight::default();
        for s in surfaces {
            match DOMAIN_SURFACES.iter().position(|d| d == s) {
                Some(i) => h.sides |= 1 << i,
                None if !h.surfaces.contains(s) => h.surfaces.push(s.clone()),
                None => {}
            }
        }
        h
    }

    /// Every surface of part `name`.
    pub fn part(name: &str) -> Highlight {
        Highlight { surfaces: vec![format!("{name}/*")], ..Default::default() }
    }

    #[cfg(test)]
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty() && self.sides == 0 && !self.domain && self.derived.is_empty()
    }

    /// What it and `o` cover together.
    pub fn and(mut self, o: Highlight) -> Highlight {
        for s in o.surfaces {
            if !self.surfaces.contains(&s) {
                self.surfaces.push(s);
            }
        }
        self.sides |= o.sides;
        self.domain |= o.domain;
        for d in o.derived {
            if !self.derived.contains(&d) {
                self.derived.push(d);
            }
        }
        self
    }

    /// Does it cover the part surface `name` ("Hull/deck")?
    pub fn takes(&self, name: &str) -> bool {
        self.surfaces.iter().any(|p| surface_matches(p, name))
    }

    /// Does it cover side `side` (0: the − side, 1: the + side) of axis `axis`?
    pub fn side(&self, axis: usize, side: usize) -> bool {
        (self.sides >> (2 * axis + side)) & 1 == 1
    }

    /// What the painted (no graphics card) geometry view shows of it: the sides it covers, or
    /// the domain.
    pub fn sides_only(&self) -> Option<crate::viewport::Highlight> {
        if self.domain {
            Some(crate::viewport::Highlight::Domain)
        } else {
            (self.sides != 0).then_some(crate::viewport::Highlight::Boundary { faces: self.sides, part: false })
        }
    }

    /// What it covers in a field scene of `case`, whose surfaces are named as the setup names
    /// them: the surfaces of the parts, the sides of the domain ("domain/x-") and the derived
    /// parts; a lattice run draws each part whole, which shows when surfaces of it do. A
    /// region's domain is all of the field scene: it is not tinted.
    pub fn in_field_scenes(&self, case: &Case) -> fluidcraft_post::highlight::Highlighted {
        let mut surfaces = self.surfaces.clone();
        surfaces.extend((0..6).filter(|k| self.side(k / 2, k % 2)).map(|k| DOMAIN_SURFACES[k].to_string()));
        let mut derived = self.derived.clone();
        derived.extend(fluidcraft_api::scenes::lattice_parts_of(case, &self.surfaces));
        fluidcraft_post::highlight::Highlighted { surfaces, derived }
    }

    /// Whether the geometry scene can show it: surfaces, sides, the domain, a physics zone, or a
    /// derived part with a shape of its own (an isosurface or a threshold needs a solution).
    pub fn shows_in_geometry(&self, case: &Case) -> bool {
        !self.surfaces.is_empty()
            || self.sides != 0
            || self.domain
            || (!self.derived.is_empty()
                && fluidcraft_api::scenes::derived_parts(case).iter().any(|p| self.derived.contains(&p.name) && derived_shape(&p.shape, 1.0, [-1.0; 3], [1.0; 3]).is_some()))
    }
}

/// What the nodes selected together in the tree cover (`selection`, two or more), else what
/// `selected` alone does.
pub fn of_selection(selected: &NodeId, selection: &[NodeId], case: &Case) -> Highlight {
    if selection.len() < 2 {
        return of_node(selected, case);
    }
    selection.iter().fold(Highlight::default(), |h, n| h.and(of_node(n, case)))
}

/// What tree node `n` covers in the 3D views (nothing for a node without a place in them).
pub fn of_node(n: &NodeId, case: &Case) -> Highlight {
    let s = &case.setup;
    let sides_of = |a: &[String], b: &[String]| Highlight::of_surfaces(&[a, b].concat());
    let found = match n {
        NodeId::Part => Some(Highlight { surfaces: vec!["*".into()], ..Default::default() }),
        NodeId::TunnelPart(p) | NodeId::Setup(SetupNode::Part(p)) => Some(Highlight::part(p)),
        NodeId::PartSurface(p, s) => Some(Highlight::of_surfaces(&[format!("{p}/{s}")])),
        NodeId::Setup(SetupNode::Boundary(r, b) | SetupNode::Damping(r, b)) => crate::setuptree::boundary(s, r, b).map(|b| Highlight::of_surfaces(&b.surfaces)),
        NodeId::Setup(SetupNode::Region(r)) => s.regions.by_name(r).map(|r| {
            // the domain's edges, and the surfaces of the parts in it
            let all: Vec<String> = r.boundaries.iter().flat_map(|b| b.surfaces.iter().cloned()).collect();
            Highlight { sides: 0, domain: true, ..Highlight::of_surfaces(&all) }
        }),
        NodeId::Setup(SetupNode::Body(b)) => s.bodies.by_name(b).map(|b| Highlight::of_surfaces(&b.surfaces)),
        NodeId::Setup(SetupNode::Periodic(r, x)) => crate::setuptree::pair(s, r, x).map(|p| sides_of(&p.side_a, &p.side_b)),
        NodeId::Setup(SetupNode::Interface(r, x)) => crate::setuptree::interface(s, r, x).map(|i| sides_of(&i.side_a, &i.side_b)),
        NodeId::Displayer(s, i) => crate::tree::field_scene_of(case, s).and_then(|f| f.displayers.get(*i)).map(|d| Highlight::of_surfaces(&d.surface_names().into_iter().map(String::from).collect::<Vec<_>>())),
        NodeId::MeshControl(m, c) => crate::tree::surface_controls_of(case, m).and_then(|cs| cs.iter().find(|x| x.name == *c)).map(|c| Highlight::of_surfaces(&c.surfaces)),
        NodeId::Obj(Kind::Report, r) => case.reports.by_name(r).and_then(|r| of_report(r, case)),
        NodeId::Obj(Kind::DerivedPart, p) => case.derived_parts.by_name(p).map(|p| Highlight { derived: vec![p.name.clone()], ..Default::default() }),
        // a field scene draws a zone by its name
        NodeId::Setup(SetupNode::Zone(_, z)) => fluidcraft_api::scenes::zone_parts(case).into_iter().find(|p| p.name == *z).map(|p| Highlight { derived: vec![p.name], ..Default::default() }),
        _ => None,
    };
    found.unwrap_or_default()
}

/// What report `r` is taken on: a load's surfaces, or the whole part when it names none; the boundaries, regions and
/// derived parts of a statistic; the openings a pressure drop is between. None for a number without a place, such as
/// the count of cells.
fn of_report(r: &Report, case: &Case) -> Option<Highlight> {
    let named = |names: &[String]| names.iter().fold(Highlight::default(), |h, n| h.and(of_name(n, case)));
    Some(match &r.kind {
        ReportKind::Surface { parts, .. } | ReportKind::Volume { parts, .. } => named(parts),
        ReportKind::PressureDrop { from, to, .. } => {
            let (from, to) = case.pressure_drop_sides(from, to);
            named(&from).and(named(&to))
        }
        ReportKind::Probe { at_part, .. } => Highlight { derived: at_part.iter().cloned().collect(), ..Default::default() },
        // a mean or a maximum of another report: where that one is taken
        ReportKind::Statistic { of, .. } => {
            let of = case.reports.by_name(of).filter(|o| !matches!(o.kind, ReportKind::Statistic { .. }))?;
            return of_report(of, case);
        }
        ReportKind::CourantMax | ReportKind::CourantMean | ReportKind::System { .. } | ReportKind::Expression { .. } => return None,
        _ if r.surfaces.is_empty() => Highlight { surfaces: vec!["*".into()], ..Default::default() },
        _ => Highlight::of_surfaces(&r.surfaces),
    })
}

/// What a name in a report covers: a boundary (by its name, or `<region>/<boundary>`), a derived part or a region, else
/// surfaces as the mesh names them ("Part/*").
fn of_name(name: &str, case: &Case) -> Highlight {
    let regions = &case.setup.regions;
    let boundaries = regions.iter().flat_map(|r| r.boundaries.iter().filter(|b| b.name == name || format!("{}/{}", r.name, b.name) == name));
    let surfaces: Vec<String> = boundaries.flat_map(|b| b.surfaces.iter().cloned()).collect();
    if !surfaces.is_empty() {
        Highlight::of_surfaces(&surfaces)
    } else if case.derived_parts.by_name(name).is_some() {
        Highlight { derived: vec![name.to_string()], ..Default::default() }
    } else if regions.by_name(name).is_some() {
        of_node(&NodeId::Setup(SetupNode::Region(name.to_string())), case)
    } else {
        Highlight::of_surfaces(&[name.to_string()])
    }
}

/// What the mouse is on in the geometry scene.
#[derive(Clone, Debug, PartialEq)]
pub enum Hit {
    /// A surface of a part, as the setup names it ("Hull/deck").
    Surface(String),
    /// A side of the domain: 0..6 for −X, +X, −Y, +Y, −Z, +Z.
    Side(usize),
    /// A derived part or a physics zone, by name.
    Derived(String),
}

/// The region and boundary that take surface `s`: a part's ("Hull/deck") or a side of the
/// domain ("domain/x-").
pub fn boundary_taking<'a>(case: &'a Case, s: &str) -> Option<(&'a str, &'a fluidcraft_case::setup::Boundary)> {
    case.setup.regions.iter().find_map(|r| r.boundaries.iter().find(|b| b.surfaces.iter().any(|x| x == s)).map(|b| (r.name.as_str(), b)))
}

/// The surface `hit` is, as the setup names it: a part's ("Hull/deck") or a side of the domain ("domain/x-").
pub fn surface(hit: &Hit) -> Option<String> {
    match hit {
        Hit::Surface(s) => Some(s.clone()),
        Hit::Side(k) => DOMAIN_SURFACES.get(*k).map(|d| d.to_string()),
        Hit::Derived(_) => None,
    }
}

/// The tree node of the part surface `s` belongs to.
fn part_node_of(case: &Case, s: &str) -> Option<NodeId> {
    let of = |name: &str| s.strip_prefix(name).is_some_and(|rest| rest.starts_with('/'));
    if !case.tunnel.parts.is_empty() {
        case.tunnel.parts.iter().find(|p| of(&p.name)).map(|p| NodeId::TunnelPart(p.name.clone()))
    } else if crate::setuptree::is_setup_case(case) {
        case.setup.parts.iter().find(|p| of(&p.name)).map(|p| NodeId::Setup(SetupNode::Part(p.name.clone())))
    } else {
        Some(NodeId::Part)
    }
}

/// The physics zone called `n`, with its region: what a scene draws under that name when no
/// derived part has it.
fn zone_called<'a>(case: &'a Case, n: &str) -> Option<(&'a str, &'a fluidcraft_case::zones::PhysicsZone)> {
    case.setup.regions.iter().find_map(|r| Some((r.name.as_str(), r.zones.by_name(n)?)))
}

/// The tree node a click on `hit` selects: a surface of a part picks the boundary that takes it
/// (the part when none does), a side of the domain its boundary (the region when none does), a
/// derived part or a physics zone itself.
pub fn owner(hit: &Hit, case: &Case) -> Option<NodeId> {
    let boundary = |r: &str, b: &fluidcraft_case::setup::Boundary| NodeId::Setup(SetupNode::Boundary(r.to_string(), b.name.clone()));
    match hit {
        Hit::Surface(s) => match boundary_taking(case, s) {
            Some((r, b)) => Some(boundary(r, b)),
            None => part_node_of(case, s),
        },
        Hit::Side(k) => match boundary_taking(case, DOMAIN_SURFACES.get(*k)?) {
            Some((r, b)) => Some(boundary(r, b)),
            None => case.setup.regions.get(0).map(|r| NodeId::Setup(SetupNode::Region(r.name.clone()))),
        },
        Hit::Derived(n) => match case.derived_parts.by_name(n) {
            Some(p) => Some(NodeId::obj(Kind::DerivedPart, &p.name)),
            None => zone_called(case, n).map(|(r, z)| NodeId::Setup(SetupNode::Zone(r.to_string(), z.name.clone()))),
        },
    }
}

/// A boundary's type as the hover label says it: "velocity inlet", "wall".
fn type_words(b: &fluidcraft_case::setup::Boundary) -> String {
    let t = crate::setuptree::boundary_type(b);
    match t.key {
        "inlet" => "velocity inlet".into(),
        "outlet" => "pressure outlet".into(),
        _ => t.word.to_lowercase(),
    }
}

/// What the label beside the mouse says of `hit`: "Inlet (velocity inlet), −X" for a side of
/// the domain, "Hull/deck: wall (Hull walls)" for a surface of a part, "Plane 1 (plane section)"
/// for a derived part, "Oak (vegetation)" for a physics zone.
pub fn hover_text(hit: &Hit, case: &Case) -> String {
    match hit {
        Hit::Surface(s) => match boundary_taking(case, s) {
            Some((_, b)) if fluidcraft_case::setup::surface_label(s) == b.name || *s == b.name => format!("{s}: {}", type_words(b)),
            Some((_, b)) => format!("{s}: {} ({})", type_words(b), b.name),
            None => format!("{s}: on no boundary"),
        },
        Hit::Side(k) => {
            let side = DOMAIN_SURFACES.get(*k).map_or_else(String::new, |d| fluidcraft_case::setup::surface_label(d));
            match DOMAIN_SURFACES.get(*k).and_then(|d| boundary_taking(case, d)) {
                Some((_, b)) => format!("{} ({}), {side}", b.name, type_words(b)),
                None => format!("Side {side} of the domain: on no boundary"),
            }
        }
        Hit::Derived(n) => match case.derived_parts.by_name(n) {
            Some(p) => format!("{n} ({})", p.shape.label().to_lowercase()),
            None => zone_called(case, n).map_or_else(|| n.clone(), |(_, z)| format!("{n} ({})", z.model.label().to_lowercase())),
        },
    }
}

/// The side of the box `lo`–`hi` the ray from `o` along `d` leaves it through (0..6 for −X, +X,
/// −Y, +Y, −Z, +Z), and where: the wall seen from inside, behind everything in the box. None
/// when the ray misses the box or the box is behind it.
pub fn exit_side(o: V3, d: V3, lo: V3, hi: V3) -> Option<(usize, V3)> {
    let (mut t0, mut t1, mut side) = (f32::NEG_INFINITY, f32::INFINITY, None);
    for a in 0..3 {
        if d[a] == 0.0 {
            if o[a] < lo[a] || o[a] > hi[a] {
                return None;
            }
            continue;
        }
        let (ta, tb) = ((lo[a] - o[a]) / d[a], (hi[a] - o[a]) / d[a]);
        let (near, far, far_side) = if ta < tb { (ta, tb, 2 * a + 1) } else { (tb, ta, 2 * a) };
        t0 = t0.max(near);
        if far < t1 {
            (t1, side) = (far, Some(far_side));
        }
    }
    if t0 > t1 || t1 < 0.0 || !t1.is_finite() {
        return None;
    }
    side.map(|s| (s, add(o, mul(d, t1))))
}

/// A derived part as the geometry scene draws it, in the drawing's units: triangles to fill
/// (see-through) and to pick, lines for its outline, and points (a point probe).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Outline {
    pub tris: Vec<[V3; 3]>,
    pub lines: Vec<Vec<V3>>,
    pub points: Vec<V3>,
}

/// Corners of the box `lo`–`hi`, corner bit `a` set: the + side of axis `a`.
fn corner(lo: V3, hi: V3, i: usize) -> V3 {
    [0, 1, 2].map(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] })
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn mul(a: V3, k: f32) -> V3 {
    a.map(|x| x * k)
}

fn dot(a: V3, b: V3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: V3) -> Option<V3> {
    let l = dot(a, a).sqrt();
    (l > 0.0 && l.is_finite()).then(|| mul(a, 1.0 / l))
}

/// Two unit vectors square to each other and to `n`.
fn across(n: V3) -> (V3, V3) {
    let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit(cross(n, a)).unwrap_or([0.0, 1.0, 0.0]);
    (u, cross(n, u))
}

/// Where the plane through `o` with normal `n` cuts the box `lo`–`hi`: the corners of the cut
/// in order around it (none when it misses the box).
pub fn plane_in_box(o: V3, n: V3, lo: V3, hi: V3) -> Vec<V3> {
    let Some(n) = unit(n) else { return vec![] };
    let mut pts: Vec<V3> = vec![];
    for i in 0..8usize {
        for b in [1usize, 2, 4] {
            if i & b != 0 {
                continue;
            }
            let (p, q) = (corner(lo, hi, i), corner(lo, hi, i | b));
            let (dp, dq) = (dot(sub(p, o), n), dot(sub(q, o), n));
            if (dp <= 0.0 && dq >= 0.0) || (dp >= 0.0 && dq <= 0.0) {
                let t = if dp == dq { 0.0 } else { dp / (dp - dq) };
                let x = add(p, mul(sub(q, p), t));
                let size = dot(sub(hi, lo), sub(hi, lo)).sqrt().max(1e-30);
                if !pts.iter().any(|y| dot(sub(*y, x), sub(*y, x)).sqrt() < 1e-6 * size) {
                    pts.push(x);
                }
            }
        }
    }
    if pts.len() < 3 {
        return vec![];
    }
    let c = mul(pts.iter().fold([0.0; 3], |s, p| add(s, *p)), 1.0 / pts.len() as f32);
    let (u, v) = across(n);
    pts.sort_by(|a, b| {
        let (da, db) = (sub(*a, c), sub(*b, c));
        dot(da, v).atan2(dot(da, u)).total_cmp(&dot(db, v).atan2(dot(db, u)))
    });
    pts
}

/// A loop of points made into triangles about its first point, and into a closed outline.
fn fan(pts: &[V3], o: &mut Outline) {
    if pts.len() < 3 {
        return;
    }
    for k in 1..pts.len() - 1 {
        o.tris.push([pts[0], pts[k], pts[k + 1]]);
    }
    let mut l = pts.to_vec();
    l.push(pts[0]);
    o.lines.push(l);
}

/// The six sides of a box, whose corner `i` has the larger number along axis `k` where bit `k` of `i` is set.
fn sides(corner: impl Fn(usize) -> V3, o: &mut Outline) {
    for q in [[0, 2, 6, 4], [1, 3, 7, 5], [0, 1, 5, 4], [2, 3, 7, 6], [0, 1, 3, 2], [4, 5, 7, 6]] {
        fan(&q.map(&corner), o);
    }
}

/// A circle of `n` points about `c` in the plane of `u` and `v` (unit vectors), radius `r`.
fn circle(c: V3, u: V3, v: V3, r: f32, n: usize) -> Vec<V3> {
    (0..=n)
        .map(|k| {
            let a = std::f32::consts::TAU * k as f32 / n as f32;
            add(c, add(mul(u, r * a.cos()), mul(v, r * a.sin())))
        })
        .collect()
}

/// A derived part as the geometry scene draws it: `k` turns metres into the drawing's units and
/// `lo`–`hi` is the domain the scene draws (a section plane is cut to it). None for a part made
/// from the solution (an isosurface, a threshold) or read from a file.
pub fn derived_shape(shape: &PartShape, k: f64, lo: V3, hi: V3) -> Option<Outline> {
    const ROUND: usize = 32;
    let f = |p: &[f64; 3]| p.map(|x| (x * k) as f32);
    let len = |x: f64| (x * k) as f32;
    let mut o = Outline::default();
    match shape {
        PartShape::Plane { origin, normal, repeat } => {
            let n = normal.map(|x| x as f32);
            let along = unit(n)?;
            for d in repeat.offsets() {
                fan(&plane_in_box(add(f(origin), mul(along, len(d))), n, lo, hi), &mut o);
            }
        }
        PartShape::Grid { origin, u, v, .. } => {
            let (p, u, v) = (f(origin), f(u), f(v));
            fan(&[p, add(p, u), add(add(p, u), v), add(p, v)], &mut o);
        }
        PartShape::Cuboid { min, max } => {
            let (a, b) = (f(min), f(max));
            sides(|i| corner(a, b, i), &mut o);
        }
        PartShape::TurnedBox { centre, size, turn } => {
            let at = fluidcraft_case::setup::ZoneShape::TurnedBox { centre: *centre, size: *size, turn: *turn }.corners();
            sides(|i| f(&at[i]), &mut o);
        }
        PartShape::Sphere { centre, radius } => {
            let (c, r) = (f(centre), len(*radius));
            if r.is_nan() || r <= 0.0 {
                return None;
            }
            let at = |i: usize, j: usize| {
                let (th, ph) = (std::f32::consts::PI * j as f32 / (ROUND / 2) as f32, std::f32::consts::TAU * i as f32 / ROUND as f32);
                add(c, mul([th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()], r))
            };
            for j in 0..ROUND / 2 {
                for i in 0..ROUND {
                    o.tris.push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
                    o.tris.push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
                }
            }
            let e = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            for (u, v) in [(e[0], e[1]), (e[0], e[2]), (e[1], e[2])] {
                o.lines.push(circle(c, u, v, r, 2 * ROUND));
            }
        }
        PartShape::Cylinder { from, to, radius } => {
            let (a, b, r) = (f(from), f(to), len(*radius));
            let axis = unit(sub(b, a))?;
            if r.is_nan() || r <= 0.0 {
                return None;
            }
            let (u, v) = across(axis);
            let (ca, cb) = (circle(a, u, v, r, ROUND), circle(b, u, v, r, ROUND));
            for i in 0..ROUND {
                o.tris.push([ca[i], ca[i + 1], cb[i + 1]]);
                o.tris.push([ca[i], cb[i + 1], cb[i]]);
                o.tris.push([a, ca[i], ca[i + 1]]);
                o.tris.push([b, cb[i + 1], cb[i]]);
            }
            for k in [0, ROUND / 4, ROUND / 2, 3 * ROUND / 4] {
                o.lines.push(vec![ca[k], cb[k]]);
            }
            o.lines.extend([ca, cb]);
        }
        PartShape::Line { from, to, .. } => o.lines.push(vec![f(from), f(to)]),
        PartShape::Point { at } => o.points.push(f(at)),
        PartShape::Isosurface { .. } | PartShape::Threshold { .. } | PartShape::Stl { .. } => return None,
    }
    let finite = o.tris.iter().flatten().chain(o.lines.iter().flatten()).chain(&o.points).all(|p| p.iter().all(|x| x.is_finite()));
    (finite && !(o.tris.is_empty() && o.lines.is_empty() && o.points.is_empty())).then_some(o)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::scene::{DerivedPart, Repeat};
    use serde_json::json;

    fn wind_tunnel() -> Case {
        Case::default()
    }

    #[test]
    fn boundaries_parts_and_regions_cover_their_surfaces() {
        let case = wind_tunnel();
        let region = case.setup.regions.get(0).unwrap().name.clone();
        // every boundary of the wind tunnel covers what it lists
        for b in case.setup.regions.get(0).unwrap().boundaries.iter() {
            let h = of_node(&NodeId::Setup(SetupNode::Boundary(region.clone(), b.name.clone())), &case);
            assert!(!h.is_empty(), "{}", b.name);
            for s in &b.surfaces {
                match DOMAIN_SURFACES.iter().position(|d| d == s) {
                    Some(i) => assert!(h.side(i / 2, i % 2), "{} {s}", b.name),
                    None => assert!(h.takes(s), "{} {s}", b.name),
                }
            }
        }
        // the inlet is the −X side alone
        let inlet = Highlight::of_surfaces(&["domain/x-".into()]);
        assert!(inlet.side(0, 0) && !inlet.side(0, 1) && inlet.surfaces.is_empty());
        // a part: all its surfaces and no other part's
        let p = Highlight::part("Hull");
        assert!(p.takes("Hull/deck") && p.takes("Hull/keel") && !p.takes("Mast/surface") && !p.takes("Hull"));
        assert!(of_node(&NodeId::Part, &case).takes("Part/surface"));
        assert_eq!(of_node(&NodeId::TunnelPart("Wing".into()), &case), Highlight::part("Wing"));
        // a surface of a part: that surface alone
        let tip = of_node(&NodeId::PartSurface("Wing".into(), "tip".into()), &case);
        assert!(tip.takes("Wing/tip") && !tip.takes("Wing/root") && tip.sides == 0, "{tip:?}");
        // the region: its domain, with the part surfaces in it
        let r = of_node(&NodeId::Setup(SetupNode::Region(region)), &case);
        assert!(r.domain && r.sides == 0 && r.takes("Part/surface"), "{r:?}");
        // nodes without a place in the views cover nothing
        assert!(of_node(&NodeId::Solver, &case).is_empty());
        assert!(of_node(&NodeId::Setup(SetupNode::Boundary("Nowhere".into(), "Inlet".into())), &case).is_empty());
    }

    #[test]
    fn nodes_selected_together_cover_what_each_of_them_covers() {
        let mut case = wind_tunnel();
        case.derived_parts.0.push(DerivedPart::new("Plane 1", PartShape::Plane { origin: [0.0; 3], normal: [0.0, 0.0, 1.0], repeat: Repeat::Single }));
        let region = case.setup.regions.get(0).unwrap().name.clone();
        let boundary = |s: &str| {
            let b = case.setup.regions.get(0).unwrap().boundaries.iter().find(|b| b.surfaces.iter().any(|x| x == s)).unwrap();
            NodeId::Setup(SetupNode::Boundary(region.clone(), b.name.clone()))
        };
        let (inlet, wall) = (boundary("domain/x-"), boundary("Part/surface"));
        let plane = NodeId::obj(Kind::DerivedPart, "Plane 1");
        // one node selected (or none together): that node alone
        assert_eq!(of_selection(&inlet, &[], &case), of_node(&inlet, &case));
        assert_eq!(of_selection(&inlet, std::slice::from_ref(&inlet), &case), of_node(&inlet, &case));
        // the inlet, the part's wall and a plane together: all three, each once
        let all = [inlet.clone(), wall.clone(), plane.clone(), wall.clone(), plane.clone()];
        let h = of_selection(&plane, &all, &case);
        assert!(h.side(0, 0) && !h.side(0, 1) && h.takes("Part/surface") && h.derived == ["Plane 1"], "{h:?}");
        assert_eq!(h.surfaces.iter().filter(|s| s.as_str() == "Part/surface").count(), 1, "{h:?}");
        assert!(!h.domain);
    }

    #[test]
    fn reports_and_derived_parts_cover_theirs() {
        let mut case = wind_tunnel();
        let mut r = fluidcraft::case::Report::new("Deck drag", ReportKind::Force { direction: [1.0, 0.0, 0.0] });
        r.surfaces = vec!["Part/deck".into(), "domain/z-".into()];
        case.reports.0.push(r);
        let h = of_node(&NodeId::obj(Kind::Report, "Deck drag"), &case);
        assert!(h.takes("Part/deck") && !h.takes("Part/keel") && h.side(2, 0));
        case.reports.0.push(fluidcraft::case::Report::new("Drag", ReportKind::Force { direction: [1.0, 0.0, 0.0] }));
        assert!(of_node(&NodeId::obj(Kind::Report, "Drag"), &case).takes("Part/keel"));
        case.derived_parts.0.push(DerivedPart::new("Plane 1", PartShape::Plane { origin: [0.0; 3], normal: [0.0, 0.0, 1.0], repeat: Repeat::Single }));
        // a flow is through what it names, not the whole part, and a pressure drop between its openings
        let mut on = |name: &str, kind: serde_json::Value| {
            let mut of = json!({"name": name});
            of.as_object_mut().unwrap().extend(kind.as_object().unwrap().clone());
            case.reports.0.push(serde_json::from_value(of).unwrap());
            of_node(&NodeId::obj(Kind::Report, name), &case)
        };
        let flow = on("Flow", json!({"type": "surface", "statistic": "volume_flow", "parts": ["Part/deck", "Plane 1"]}));
        assert!(flow.takes("Part/deck") && !flow.takes("Part/keel") && flow.derived == ["Plane 1"], "{flow:?}");
        let inlet = on("At the inlet", json!({"type": "surface", "statistic": "mass_flow", "parts": ["Inlet"]}));
        assert!(inlet.side(0, 0) && !inlet.side(0, 1) && inlet.surfaces.is_empty(), "{inlet:?}");
        let drop = on("Drop", json!({"type": "pressure_drop"}));
        assert!(drop.side(0, 0) && drop.side(0, 1) && !drop.side(1, 0) && drop.surfaces.is_empty(), "{drop:?}");
        assert!(on("In all of it", json!({"type": "volume", "statistic": "volume", "parts": ["Tunnel"]})).domain);
        let mean = on("Mean", json!({"type": "statistic", "of": "Deck drag", "statistic": "mean"}));
        assert!(mean.takes("Part/deck") && !mean.takes("Part/keel"), "{mean:?}");
        // a number without a place covers nothing
        assert!(on("Cells", json!({"type": "system", "quantity": "cell_count"})).is_empty());
        assert!(on("Twice", json!({"type": "expression", "expression": "2 * ${Drag}"})).is_empty());
        let d = of_node(&NodeId::obj(Kind::DerivedPart, "Plane 1"), &case);
        assert_eq!(d.derived, ["Plane 1"]);
        assert!(d.shows_in_geometry(&case));
        // an isosurface needs a solution: the geometry scene cannot show it
        let iso = PartShape::Isosurface { field: fluidcraft_case::scene::FieldRef::new("Pressure"), value: 0.0, repeat: Repeat::Single, smooth_geometry: 0 };
        case.derived_parts.0.push(DerivedPart::new("Iso", iso));
        assert!(!of_node(&NodeId::obj(Kind::DerivedPart, "Iso"), &case).shows_in_geometry(&case));
    }

    #[test]
    fn a_click_picks_the_boundary_that_takes_the_surface_and_says_what_it_is() {
        let mut case = wind_tunnel();
        let region = case.setup.regions.get(0).unwrap().name.clone();
        let (inlet, part) = {
            let r = case.setup.regions.get(0).unwrap();
            let taking = |s: &str| r.boundaries.iter().find(|b| b.surfaces.iter().any(|x| x == s)).unwrap().name.clone();
            (taking("domain/x-"), taking("Part/surface"))
        };
        assert_eq!(owner(&Hit::Side(0), &case), Some(NodeId::Setup(SetupNode::Boundary(region.clone(), inlet.clone()))));
        assert_eq!(owner(&Hit::Surface("Part/surface".into()), &case), Some(NodeId::Setup(SetupNode::Boundary(region.clone(), part.clone()))));
        // the label: name, type and side, in X, Y and Z words
        assert_eq!(hover_text(&Hit::Side(0), &case), format!("{inlet} (velocity inlet), \u{2212}X"));
        assert!(hover_text(&Hit::Surface("Part/surface".into()), &case).starts_with("Part/surface: wall"));
        // a surface no boundary takes picks its part
        assert_eq!(owner(&Hit::Surface("Part/other".into()), &case), Some(NodeId::Part));
        assert_eq!(hover_text(&Hit::Surface("Part/other".into()), &case), "Part/other: on no boundary");
        // a side no boundary takes picks the region
        for b in case.setup.regions.0[0].boundaries.0.iter_mut() {
            b.surfaces.retain(|s| s != "domain/z+");
        }
        assert_eq!(owner(&Hit::Side(5), &case), Some(NodeId::Setup(SetupNode::Region(region))));
        assert_eq!(hover_text(&Hit::Side(5), &case), "Side +Z of the domain: on no boundary");
        // a derived part picks itself
        case.derived_parts.0.push(DerivedPart::new("Plane 1", PartShape::Plane { origin: [0.0; 3], normal: [0.0, 0.0, 1.0], repeat: Repeat::Single }));
        assert_eq!(owner(&Hit::Derived("Plane 1".into()), &case), Some(NodeId::obj(Kind::DerivedPart, "Plane 1")));
        assert_eq!(hover_text(&Hit::Derived("Plane 1".into()), &case), "Plane 1 (plane section)");
        assert_eq!(owner(&Hit::Derived("Gone".into()), &case), None);
        // and so does a physics zone, which the geometry and the field scenes show like one
        let region = case.setup.regions.get(0).unwrap().name.clone();
        let oak = serde_json::from_value(serde_json::json!({"name": "Oak", "shape": {"type": "sphere", "centre": [0.0, 0.0, 5.0], "radius": 3.0}, "model": {"type": "vegetation", "plant": "tree"}})).unwrap();
        case.setup.regions.0[0].zones.0.push(oak);
        let node = NodeId::Setup(SetupNode::Zone(region, "Oak".into()));
        assert_eq!(owner(&Hit::Derived("Oak".into()), &case), Some(node.clone()));
        assert_eq!(hover_text(&Hit::Derived("Oak".into()), &case), "Oak (vegetation)");
        assert_eq!(of_node(&node, &case).in_field_scenes(&case).derived, ["Oak"]);
        assert!(of_node(&node, &case).shows_in_geometry(&case));
        // no word for a direction but X, Y and Z
        for k in 0..6 {
            let t = hover_text(&Hit::Side(k), &case).to_lowercase();
            for w in ["up", "down", "left", "right", "top", "bottom", "upstream", "downstream"] {
                assert!(!t.split(|c: char| !c.is_alphanumeric()).any(|x| x == w), "{t}");
            }
        }
    }

    #[test]
    fn a_ray_into_the_domain_picks_the_wall_seen_from_inside() {
        let (lo, hi) = ([0.0; 3], [4.0, 2.0, 1.0]);
        // from in front of −X looking along +X: the far wall, +X
        let (s, p) = exit_side([-1.0, 1.0, 0.5], [1.0, 0.0, 0.0], lo, hi).unwrap();
        assert_eq!(s, 1);
        assert!((p[0] - 4.0).abs() < 1e-6);
        // from above looking down a little slanted: the floor, −Z
        assert_eq!(exit_side([2.0, 1.0, 5.0], [0.1, 0.0, -1.0], lo, hi).unwrap().0, 4);
        // from inside, along −Y: the −Y wall
        assert_eq!(exit_side([2.0, 1.0, 0.5], [0.0, -1.0, 0.0], lo, hi).unwrap().0, 2);
        // past the box, and with the box behind the eye
        assert!(exit_side([-1.0, 5.0, 0.5], [1.0, 0.0, 0.0], lo, hi).is_none());
        assert!(exit_side([5.0, 1.0, 0.5], [1.0, 0.0, 0.0], lo, hi).is_none());
    }

    #[test]
    fn a_plane_is_cut_to_the_box() {
        let (lo, hi) = ([0.0; 3], [4.0, 2.0, 1.0]);
        // a plane square to Z through the middle: the box's cross-section, a 4 × 2 rectangle
        let p = plane_in_box([1.0, 1.0, 0.5], [0.0, 0.0, 2.0], lo, hi);
        assert_eq!(p.len(), 4);
        assert!(p.iter().all(|q| (q[2] - 0.5).abs() < 1e-6));
        let area: f32 = (1..3).map(|k| 0.5 * dot(cross(sub(p[k], p[0]), sub(p[k + 1], p[0])), [0.0, 0.0, 1.0]).abs()).sum();
        assert!((area - 8.0).abs() < 1e-4, "{area}");
        // a slanted plane through a corner region: a triangle; one that misses the box: nothing
        assert_eq!(plane_in_box([0.5, 0.0, 0.0], [1.0, 1.0, 1.0], lo, hi).len(), 3);
        assert!(plane_in_box([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], lo, hi).is_empty());
        assert!(plane_in_box([0.0; 3], [0.0; 3], lo, hi).is_empty());
    }

    #[test]
    fn derived_parts_have_shapes_in_the_drawings_units() {
        let (lo, hi) = ([-10.0; 3], [10.0; 3]);
        // metres to millimetres: a plane at z = 2 m sits at 2000 in a drawing in mm (cut to a
        // box that big)
        let plane = PartShape::Plane { origin: [0.0, 0.0, 2.0], normal: [0.0, 0.0, 1.0], repeat: Repeat::Single };
        let o = derived_shape(&plane, 1000.0, [-5000.0; 3], [5000.0; 3]).unwrap();
        assert_eq!((o.tris.len(), o.lines.len()), (2, 1));
        assert!(o.tris.iter().flatten().all(|p| (p[2] - 2000.0).abs() < 1e-2));
        // three planes 1 m apart
        let three = PartShape::Plane { origin: [0.0; 3], normal: [1.0, 0.0, 0.0], repeat: Repeat::Range { count: 3, first: -1.0, last: 1.0 } };
        assert_eq!(derived_shape(&three, 1.0, lo, hi).unwrap().lines.len(), 3);
        let cuboid = derived_shape(&PartShape::Cuboid { min: [0.0; 3], max: [1.0; 3] }, 1.0, lo, hi).unwrap();
        assert_eq!((cuboid.tris.len(), cuboid.lines.len()), (12, 6));
        let ball = derived_shape(&PartShape::Sphere { centre: [1.0, 0.0, 0.0], radius: 0.5 }, 1.0, lo, hi).unwrap();
        assert!(ball.tris.iter().flatten().all(|p| (dot(sub(*p, [1.0, 0.0, 0.0]), sub(*p, [1.0, 0.0, 0.0])).sqrt() - 0.5).abs() < 1e-4));
        assert!(derived_shape(&PartShape::Cylinder { from: [0.0; 3], to: [0.0, 0.0, 1.0], radius: 0.2 }, 1.0, lo, hi).is_some());
        assert!(derived_shape(&PartShape::Cylinder { from: [0.0; 3], to: [0.0; 3], radius: 0.2 }, 1.0, lo, hi).is_none());
        assert_eq!(derived_shape(&PartShape::Point { at: [1.0, 2.0, 3.0] }, 1.0, lo, hi).unwrap().points, [[1.0, 2.0, 3.0]]);
        assert_eq!(derived_shape(&PartShape::Line { from: [0.0; 3], to: [1.0; 3], points: 0 }, 1.0, lo, hi).unwrap().lines.len(), 1);
        assert!(derived_shape(&PartShape::Stl { path: "x.stl".into(), scale: 1.0 }, 1.0, lo, hi).is_none());
    }
}
