// SPDX-License-Identifier: AGPL-3.0-or-later
//! Buildings from map data: an OpenStreetMap area as closed solids.
//!
//! The file is an Overpass API reply with `out geom`, or a GeoJSON FeatureCollection, in
//! longitude and latitude (WGS 84). Each building is its footprint drawn up to its height, in
//! metres in a flat projection about the middle of the file's buildings: x east, y north, z up
//! from the ground at z = 0. Courtyards are holes. Nothing is read over the network.
//!
//! * Where an outline is covered by `building:part` areas (at least half of it), the parts stand
//!   for the building (the [Simple 3D Buildings] rule); a small part inside a large outline, a
//!   minaret or a lift tower, does not remove the outline.
//! * A height comes from `height` (m, or feet as `80'`; the largest of `30;60`), else
//!   `building:levels` × the level height, else the default height. `min_height` and
//!   `building:min_level` lift the bottom.
//! * `building=no`, things indoors or underground, and roofs that stand on posts (`roof`
//!   without a raised bottom) are left out and counted.
//!
//! The solids may overlap or share walls. Both solvers take their union: the lattice in its cells
//! ([`crate::geometry::TriMesh::with_solids`]), the finite-volume mesher by how many of them a
//! point is in ([`fluidcraft_mesh::shells`]). Tag texts are read as data: only the numbers and the
//! few words above are used.
//!
//! [Simple 3D Buildings]: https://wiki.openstreetmap.org/wiki/Simple_3D_Buildings

use crate::geometry::V3;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

/// The height of a building that says neither its height nor its levels, m.
pub const DEFAULT_HEIGHT: f64 = 10.0;
/// The height of one level (storey), m.
pub const LEVEL_HEIGHT: f64 = 3.0;
/// The credit OpenStreetMap asks for on what is made from its data.
pub const CREDIT: &str = "© OpenStreetMap contributors";

/// Points nearer than this are one, m.
const SAME: f64 = 0.05;
/// The most points an outline and its courtyards may have together: a way of OpenStreetMap has at
/// most 2000, and the triangulation's time grows with the square of the points or worse.
const MAX_CORNERS: usize = 4000;

/// The part of the file to take: a building is taken when the middle of its footprint's box is
/// inside.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Crop {
    /// `[west, south, east, north]` in degrees of longitude and latitude.
    Degrees([f64; 4]),
    /// `[x_min, y_min, x_max, y_max]` in metres east and north of the origin an import of the
    /// whole file reports (before any turning).
    Metres([f64; 4]),
}

/// How a file becomes buildings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    pub crop: Option<Crop>,
    /// The bearing the wind comes from, degrees clockwise from north (225: from the south-west).
    /// The model is turned so that wind runs along +X; without it x is east and y north.
    pub wind_from: Option<f64>,
    pub default_height: f64,
    pub level_height: f64,
}

impl Default for Options {
    fn default() -> Self {
        Options { crop: None, wind_from: None, default_height: DEFAULT_HEIGHT, level_height: LEVEL_HEIGHT }
    }
}

/// Where the buildings' heights came from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub struct HeightSources {
    /// The `height` tag.
    pub height: usize,
    /// `building:levels` × the level height.
    pub levels: usize,
    /// Neither: the default height.
    pub default: usize,
}

/// What an import made.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Report {
    /// Buildings and building parts made.
    pub buildings: usize,
    /// How many of them are `building:part` areas.
    pub building_parts: usize,
    /// Outlines left out because their parts stand for them.
    pub outlines_replaced: usize,
    /// Outlines kept although they have parts, which cover less than half of them.
    pub outlines_kept_with_parts: usize,
    pub height_from: HeightSources,
    /// Height tags with several values (`30;60`), of which the largest is taken.
    pub several_heights: usize,
    /// What was left out, by why.
    pub left_out: BTreeMap<String, usize>,
    /// Longitude and latitude of the model's x = 0, y = 0.
    pub origin_lon_lat: [f64; 2],
    /// How far the model is turned about the vertical axis through the origin, degrees,
    /// counter-clockwise seen from above (negative: clockwise).
    pub turned_deg: f64,
    /// East and north as directions in the model.
    pub east_in_model: [f64; 2],
    pub north_in_model: [f64; 2],
    /// The buildings' box in the model, m.
    pub min_m: [f64; 3],
    pub max_m: [f64; 3],
    pub tallest_m: f64,
    /// The Overpass reply carries a remark (a time-out, say): it may not hold every building.
    pub may_be_incomplete: bool,
}

/// The buildings' triangles, outward-wound, by what they are.
#[derive(Clone, Debug, Default)]
pub struct Built {
    pub walls: Vec<[V3; 3]>,
    pub roofs: Vec<[V3; 3]>,
    pub bottoms: Vec<[V3; 3]>,
    pub report: Report,
}

/// How far to turn a drawing with x to the east and y to the north about the vertical axis, degrees
/// counter-clockwise seen from above (−180 < turn ≤ 180), so that the wind from the bearing
/// `wind_from` (degrees clockwise from north) runs along +X.
pub fn turn_into_wind(wind_from: f64) -> f64 {
    // a wind from the west, 270°, runs along +X as the drawing is
    let t = (wind_from - 270.0).rem_euclid(360.0);
    if t > 180.0 {
        t - 360.0
    } else {
        t
    }
}

/// Whether `file` is a map, by its name, and not a model (STL, 3MF, STEP).
pub fn is_map(file: &Path) -> bool {
    file.extension().is_some_and(|e| ["json", "geojson"].iter().any(|m| e.eq_ignore_ascii_case(m)))
}

/// The buildings of the map file `file`.
pub fn read(file: &Path, o: &Options) -> Result<Built, String> {
    let shown = std::path::absolute(file).unwrap_or_else(|_| file.to_path_buf());
    let text = std::fs::read_to_string(file).map_err(|e| format!("{}: {e}", shown.display()))?;
    build(&text, o).map_err(|e| format!("{}: {e}", shown.display()))
}

/// The buildings of a map file's text.
pub fn build(text: &str, o: &Options) -> Result<Built, String> {
    if o.wind_from.is_some_and(|b| !b.is_finite()) {
        return Err("wind_from must be a bearing in degrees".into());
    }
    if ![o.default_height, o.level_height].iter().all(|v| v.is_finite() && *v > 0.0) {
        return Err("default_height and level_height must be above 0 m".into());
    }
    if let Some(Crop::Degrees(c) | Crop::Metres(c)) = o.crop {
        if !(c.iter().all(|v| v.is_finite()) && c[0] < c[2] && c[1] < c[3]) {
            return Err("the crop is a rectangle from its lower to its higher corner: [west, south, east, north] in degrees, or [x_min, y_min, x_max, y_max] in metres".into());
        }
    }
    let v: Value = serde_json::from_str(text.trim_start_matches('\u{feff}')).map_err(|e| format!("the file is not JSON ({e}): give an Overpass reply (`out geom`) or GeoJSON"))?;
    let mut report = Report { may_be_incomplete: v.get("remark").is_some(), ..Default::default() };
    let features = if let Some(elements) = v.get("elements").and_then(Value::as_array) {
        overpass_features(elements, &mut report.left_out)?
    } else if v.get("type").and_then(Value::as_str) == Some("FeatureCollection") {
        geojson_features(v.get("features").and_then(Value::as_array).map_or(&[][..], |f| f))
    } else {
        return Err("the file is neither an Overpass reply (`elements`) nor a GeoJSON FeatureCollection".into());
    };

    // the heights, and what is no solid building
    let mut solids = vec![];
    for f in features {
        match heights(&f.tags, o) {
            Ok(h) => solids.push((f, h)),
            Err(why) => *report.left_out.entry(why.into()).or_default() += 1,
        }
    }

    // the origin: the middle of the file's buildings
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in solids.iter().flat_map(|(f, _)| f.polygons.iter()).flat_map(|p| p.outer.iter()) {
        if !(p[0].abs() <= 180.0 && p[1].abs() <= 90.0) {
            return Err("the coordinates must be longitude and latitude in degrees (WGS 84)".into());
        }
        for a in 0..2 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    if solids.is_empty() || !lo[0].is_finite() {
        return Err(no_building(&report.left_out));
    }
    let origin = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
    report.origin_lon_lat = origin;
    // metres per degree at the origin's latitude (WGS 84)
    let phi = origin[1].to_radians();
    let per = [111_412.84 * phi.cos() - 93.5 * (3.0 * phi).cos(), 111_132.92 - 559.82 * (2.0 * phi).cos() + 1.175 * (4.0 * phi).cos()];
    let metres = |p: P| [(p[0] - origin[0]) * per[0], (p[1] - origin[1]) * per[1]];
    let inside_crop = |outer: &[P]| match o.crop {
        None => true,
        Some(c) => {
            let (lo, hi) = bounds(outer);
            let mid = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
            let (c, mid) = match c {
                Crop::Degrees(c) => (c, [origin[0] + mid[0] / per[0], origin[1] + mid[1] / per[1]]),
                Crop::Metres(c) => (c, mid),
            };
            mid[0] >= c[0] && mid[0] <= c[2] && mid[1] >= c[1] && mid[1] <= c[3]
        }
    };

    // each building's outlines in metres, cleaned, and those inside the crop
    let mut shapes = vec![];
    for (f, h) in solids {
        let mut kept = vec![];
        let mut outside = false;
        for p in f.polygons {
            if p.outer.len() + p.holes.iter().map(Vec::len).sum::<usize>() > MAX_CORNERS {
                *report.left_out.entry(TOO_MANY_POINTS.into()).or_default() += 1;
                continue;
            }
            let outer = clean(&p.outer.iter().map(|&q| metres(q)).collect::<Vec<_>>());
            let mut holes: Vec<Vec<P>> = p.holes.iter().map(|h| clean(&h.iter().map(|&q| metres(q)).collect::<Vec<_>>())).filter(|h| h.len() >= 3).collect();
            pull_apart(&outer, &mut holes);
            if outer.len() < 3 || self_intersects(&outer, &holes) {
                *report.left_out.entry(BAD_OUTLINE.into()).or_default() += 1;
                continue;
            }
            if !inside_crop(&outer) {
                outside = true;
                continue;
            }
            kept.push(Polygon { outer, holes });
        }
        if kept.is_empty() {
            if outside {
                *report.left_out.entry("outside the crop".into()).or_default() += 1;
            }
            continue;
        }
        shapes.push((Feature { tags: f.tags, polygons: kept }, h));
    }
    if shapes.is_empty() {
        return Err(match o.crop {
            Some(_) if report.left_out.contains_key("outside the crop") => "no building is inside the crop".into(),
            _ => no_building(&report.left_out),
        });
    }

    let turn = o.wind_from.map_or(0.0, turn_into_wind);
    let (s, c) = turn.to_radians().sin_cos();
    let turned = |p: P| [c * p[0] - s * p[1], s * p[0] + c * p[1]];
    report.turned_deg = turn;
    report.east_in_model = [c, s];
    report.north_in_model = [-s, c];

    let parts: Vec<&Polygon> = shapes.iter().filter(|(f, _)| is_part(&f.tags)).flat_map(|(f, _)| f.polygons.iter()).collect();
    let mut built = Built::default();
    for (f, h) in &shapes {
        let part = is_part(&f.tags);
        if !part {
            let covered = coverage(&f.polygons, &parts);
            if covered >= 0.5 {
                report.outlines_replaced += 1;
                continue;
            }
            if covered > 0.0 {
                report.outlines_kept_with_parts += 1;
            }
        }
        let mut made = false;
        for p in &f.polygons {
            // outer rings counter-clockwise, holes clockwise: walls face away from the solid
            let outer = wound(p.outer.iter().map(|&q| turned(q)).collect(), true);
            let holes: Vec<Vec<P>> = p.holes.iter().map(|h| wound(h.iter().map(|&q| turned(q)).collect(), false)).collect();
            let Some(cap) = triangulate(&outer, &holes) else {
                *report.left_out.entry(BAD_OUTLINE.into()).or_default() += 1;
                continue;
            };
            made = true;
            let at = |p: P, z: f64| [p[0], p[1], z];
            for ring in std::iter::once(&outer).chain(holes.iter()) {
                for i in 0..ring.len() {
                    let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
                    built.walls.push([at(a, h.bottom), at(b, h.bottom), at(b, h.top)]);
                    built.walls.push([at(a, h.bottom), at(b, h.top), at(a, h.top)]);
                }
            }
            for [a, b, c] in cap {
                built.roofs.push([at(a, h.top), at(b, h.top), at(c, h.top)]);
                built.bottoms.push([at(a, h.bottom), at(c, h.bottom), at(b, h.bottom)]);
            }
        }
        if !made {
            continue;
        }
        report.buildings += 1;
        report.building_parts += part as usize;
        report.several_heights += h.several as usize;
        match h.source {
            Source::Height => report.height_from.height += 1,
            Source::Levels => report.height_from.levels += 1,
            Source::Default => report.height_from.default += 1,
        }
    }
    if report.buildings == 0 {
        return Err(no_building(&report.left_out));
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for v in built.walls.iter().chain(&built.roofs).flatten() {
        for a in 0..3 {
            lo[a] = lo[a].min(v[a]);
            hi[a] = hi[a].max(v[a]);
        }
    }
    (report.min_m, report.max_m, report.tallest_m) = (lo, hi, hi[2]);
    built.report = report;
    Ok(built)
}

const BAD_OUTLINE: &str = "an outline that crosses itself or encloses no area";
const OPEN_OUTLINE: &str = "an outline that does not close";
const TOO_MANY_POINTS: &str = "an outline with more than 4000 points";

fn no_building(left_out: &BTreeMap<String, usize>) -> String {
    let why: Vec<String> = left_out.iter().map(|(k, n)| format!("{n} × {k}")).collect();
    match why.is_empty() {
        true => "there is no building in the file: it needs `building` or `building:part` areas".into(),
        false => format!("there is no building in the file that can be made ({})", why.join(", ")),
    }
}

/// A point of a ring: longitude and latitude, or metres east and north.
type P = [f64; 2];

/// An outline with its courtyards, the closing point not repeated.
struct Polygon {
    outer: Vec<P>,
    holes: Vec<Vec<P>>,
}

struct Feature {
    tags: BTreeMap<String, String>,
    polygons: Vec<Polygon>,
}

#[derive(Clone, Copy, PartialEq)]
enum Source {
    Height,
    Levels,
    Default,
}

struct Heights {
    bottom: f64,
    top: f64,
    source: Source,
    several: bool,
}

fn has(tags: &BTreeMap<String, String>, key: &str) -> bool {
    tags.get(key).is_some_and(|v| v != "no")
}

fn is_part(tags: &BTreeMap<String, String>) -> bool {
    has(tags, "building:part")
}

/// A length tag in metres: "80", "80 m", "12,5", "100'" or "ft", and of "30;60" the largest
/// (the flag says there were several). None when nothing in it reads as a length up to 1000 m.
fn length(text: &str) -> Option<(f64, bool)> {
    let one = |s: &str| {
        let s = s.trim();
        let (s, unit) = match s.strip_suffix('\'').or_else(|| s.strip_suffix("ft")) {
            Some(feet) => (feet, 0.3048),
            None => (s.strip_suffix('m').unwrap_or(s), 1.0),
        };
        let mut s = s.trim().to_string();
        if s.matches(',').count() == 1 && !s.contains('.') {
            s = s.replace(',', ".");
        }
        s.parse::<f64>().ok().map(|v| v * unit).filter(|v| (0.0..=1000.0).contains(v))
    };
    let several = text.split(';').filter(|s| !s.trim().is_empty()).count() > 1;
    text.split(';').filter_map(one).reduce(f64::max).map(|v| (v, several))
}

/// The bottom and top of a building, or why it is no solid building.
fn heights(tags: &BTreeMap<String, String>, o: &Options) -> Result<Heights, &'static str> {
    if tags.get("location").is_some_and(|l| l == "underground" || l == "indoor") {
        return Err("indoors or underground");
    }
    let tag = |k: &str| tags.get(k).and_then(|v| length(v));
    let levels = |k: &str| tag(k).map(|(n, _)| n * o.level_height);
    let (mut top, source, several) = if let Some((h, several)) = tag("height").filter(|h| h.0 > 0.0) {
        (h, Source::Height, several)
    } else if let Some(h) = levels("building:levels").filter(|h| *h > 0.0) {
        (h, Source::Levels, false)
    } else {
        (o.default_height, Source::Default, false)
    };
    let bottom = tag("min_height").map(|h| h.0).or_else(|| levels("building:min_level")).unwrap_or(0.0);
    let roof = tags.get(if is_part(tags) { "building:part" } else { "building" }).is_some_and(|v| v == "roof");
    if roof && bottom <= 0.0 {
        return Err("an open roof on posts");
    }
    if top <= bottom {
        if source != Source::Default {
            return Err("no height above its min_height");
        }
        top = bottom + o.level_height;
    }
    Ok(Heights { bottom, top, source, several })
}

fn tags_of(v: Option<&Value>) -> BTreeMap<String, String> {
    let text = |(k, v): (&String, &Value)| match v {
        Value::String(s) => Some((k.clone(), s.clone())),
        Value::Number(n) => Some((k.clone(), n.to_string())),
        _ => None,
    };
    v.and_then(Value::as_object).map(|m| m.iter().filter_map(text).collect()).unwrap_or_default()
}

/// An Overpass `geometry` list as longitude and latitude; None without one.
fn line(v: Option<&Value>) -> Option<Vec<P>> {
    let pts: Vec<P> = v?.as_array()?.iter().filter_map(|p| Some([p.get("lon")?.as_f64()?, p.get("lat")?.as_f64()?])).collect();
    (!pts.is_empty()).then_some(pts)
}

fn meet(a: P, b: P) -> bool {
    (a[0] - b[0]).abs() < 1e-7 && (a[1] - b[1]).abs() < 1e-7
}

/// Join a relation's ways end to end into rings; returns them and how many did not close.
fn join(mut ways: Vec<Vec<P>>) -> (Vec<Vec<P>>, usize) {
    let (mut rings, mut open) = (vec![], 0);
    while let Some(mut r) = ways.pop() {
        loop {
            let (first, last) = (r[0], r[r.len() - 1]);
            if r.len() > 3 && meet(first, last) {
                r.pop();
                rings.push(r);
                break;
            }
            let Some(i) = ways.iter().position(|w| meet(w[0], last) || meet(w[w.len() - 1], last)) else {
                open += 1;
                break;
            };
            let mut next = ways.swap_remove(i);
            if !meet(next[0], last) {
                next.reverse();
            }
            r.extend(next.into_iter().skip(1));
        }
    }
    (rings, open)
}

fn overpass_features(elements: &[Value], left_out: &mut BTreeMap<String, usize>) -> Result<Vec<Feature>, String> {
    let kind = |e: &Value| e.get("type").and_then(Value::as_str).unwrap_or("").to_string();
    let building = |t: &BTreeMap<String, String>| has(t, "building") || is_part(t);
    // the outer ways of the building relations: tagged on their own too, they count once
    let mut in_relation: BTreeSet<(u64, bool)> = BTreeSet::new();
    for e in elements.iter().filter(|e| kind(e) == "relation") {
        let tags = tags_of(e.get("tags"));
        if !building(&tags) || tags.get("type").is_some_and(|t| t == "building") {
            continue;
        }
        for m in e.get("members").and_then(Value::as_array).into_iter().flatten() {
            if m.get("role").and_then(Value::as_str) != Some("inner") {
                if let Some(id) = m.get("ref").and_then(Value::as_u64) {
                    in_relation.insert((id, is_part(&tags)));
                }
            }
        }
    }
    let mut features = vec![];
    let (mut seen, mut with_geometry) = (0, 0);
    for e in elements {
        let tags = tags_of(e.get("tags"));
        if !building(&tags) {
            continue;
        }
        match kind(e).as_str() {
            "way" => {
                seen += 1;
                let Some(mut ring) = line(e.get("geometry")) else { continue };
                with_geometry += 1;
                if e.get("id").and_then(Value::as_u64).is_some_and(|id| in_relation.contains(&(id, is_part(&tags)))) {
                    continue;
                }
                if ring.len() < 4 || !meet(ring[0], ring[ring.len() - 1]) {
                    *left_out.entry(OPEN_OUTLINE.into()).or_default() += 1;
                    continue;
                }
                ring.pop();
                features.push(Feature { tags, polygons: vec![Polygon { outer: ring, holes: vec![] }] });
            }
            // a `type=building` relation only groups an outline and its parts, listed themselves
            "relation" if tags.get("type").is_none_or(|t| t != "building") => {
                seen += 1;
                let (mut outers, mut inners) = (vec![], vec![]);
                for m in e.get("members").and_then(Value::as_array).into_iter().flatten() {
                    let Some(way) = line(m.get("geometry")) else { continue };
                    match m.get("role").and_then(Value::as_str) {
                        Some("inner") => inners.push(way),
                        _ => outers.push(way),
                    }
                }
                if outers.is_empty() {
                    continue;
                }
                with_geometry += 1;
                let (outers, open) = join(outers);
                let (inners, _) = join(inners);
                if open > 0 {
                    *left_out.entry(OPEN_OUTLINE.into()).or_default() += open;
                }
                let mut polygons: Vec<Polygon> = outers.into_iter().map(|outer| Polygon { outer, holes: vec![] }).collect();
                for hole in inners {
                    // the smallest ring around it: a block may stand in another block's courtyard
                    let around = polygons.iter_mut().filter(|p| hole.iter().any(|&q| point_inside(&p.outer, q)));
                    if let Some(p) = around.min_by(|a, b| signed_area(&a.outer).abs().total_cmp(&signed_area(&b.outer).abs())) {
                        p.holes.push(hole);
                    }
                }
                if !polygons.is_empty() {
                    features.push(Feature { tags, polygons });
                }
            }
            _ => {}
        }
    }
    if seen > 0 && with_geometry == 0 {
        return Err("the file's buildings have no geometry: ask Overpass for `out geom`".into());
    }
    Ok(features)
}

fn geojson_features(features: &[Value]) -> Vec<Feature> {
    let tags: Vec<BTreeMap<String, String>> = features.iter().map(|f| tags_of(f.get("properties"))).collect();
    // a file with building tags is taken by them; one without any is all buildings
    let tagged = tags.iter().any(|t| t.contains_key("building") || t.contains_key("building:part"));
    let ring = |v: &Value| {
        let mut r: Vec<P> = v.as_array().into_iter().flatten().filter_map(|p| Some([p.get(0)?.as_f64()?, p.get(1)?.as_f64()?])).collect();
        if r.len() > 1 && meet(r[0], r[r.len() - 1]) {
            r.pop();
        }
        r
    };
    let polygon = |v: &Value| {
        let mut rings = v.as_array().into_iter().flatten().map(ring);
        let outer = rings.next()?;
        (!outer.is_empty()).then(|| Polygon { outer, holes: rings.filter(|r| !r.is_empty()).collect() })
    };
    let mut out = vec![];
    for (f, mut tags) in features.iter().zip(tags) {
        if !tagged {
            tags.insert("building".into(), "yes".into());
        } else if !has(&tags, "building") && !is_part(&tags) {
            continue;
        }
        let Some(g) = f.get("geometry") else { continue };
        let coords = g.get("coordinates");
        let polygons: Vec<Polygon> = match g.get("type").and_then(Value::as_str) {
            Some("Polygon") => coords.and_then(polygon).into_iter().collect(),
            Some("MultiPolygon") => coords.and_then(Value::as_array).into_iter().flatten().filter_map(polygon).collect(),
            _ => continue,
        };
        if !polygons.is_empty() {
            out.push(Feature { tags, polygons });
        }
    }
    out
}

/// Twice the signed area of the triangle a, b, c: positive counter-clockwise.
fn orient(a: P, b: P, c: P) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn distance(a: P, b: P) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn signed_area(r: &[P]) -> f64 {
    0.5 * (0..r.len()).map(|i| orient([0.0; 2], r[i], r[(i + 1) % r.len()])).sum::<f64>()
}

fn wound(mut r: Vec<P>, counter_clockwise: bool) -> Vec<P> {
    if (signed_area(&r) > 0.0) != counter_clockwise {
        r.reverse();
    }
    r
}

fn bounds(r: &[P]) -> (P, P) {
    r.iter().fold(([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]), |(lo, hi), p| ([lo[0].min(p[0]), lo[1].min(p[1])], [hi[0].max(p[0]), hi[1].max(p[1])]))
}

fn point_inside(r: &[P], p: P) -> bool {
    let mut inside = false;
    for i in 0..r.len() {
        let (a, b) = (r[i], r[(i + 1) % r.len()]);
        if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) {
            inside = !inside;
        }
    }
    inside
}

/// A ring without repeated points and points on a straight line.
fn clean(ring: &[P]) -> Vec<P> {
    let mut v: Vec<P> = vec![];
    for &p in ring {
        if v.last().is_none_or(|&q| distance(q, p) > SAME) {
            v.push(p);
        }
    }
    while v.len() > 1 && distance(v[0], v[v.len() - 1]) <= SAME {
        v.pop();
    }
    loop {
        let n = v.len();
        if n < 3 {
            return v;
        }
        let flat = (0..n).find(|&i| {
            let (a, b, c) = (v[(i + n - 1) % n], v[i], v[(i + 1) % n]);
            let l = distance(a, c);
            l <= SAME || orient(a, c, b).abs() / l < 1e-3
        });
        match flat {
            Some(i) => {
                v.remove(i);
            }
            None => return v,
        }
    }
}

/// Move each courtyard corner that touches the outline or another courtyard 2 cm into its own
/// courtyard: maps draw them sharing corners, and the triangulation needs them apart.
fn pull_apart(outer: &[P], holes: &mut [Vec<P>]) {
    let touches = |p: P, ring: &[P]| {
        (0..ring.len()).any(|i| {
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            let d = [b[0] - a[0], b[1] - a[1]];
            let t = (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / (d[0] * d[0] + d[1] * d[1]).max(1e-12)).clamp(0.0, 1.0);
            distance(p, [a[0] + t * d[0], a[1] + t * d[1]]) <= SAME
        })
    };
    let drawn = holes.to_vec();
    for (k, hole) in holes.iter_mut().enumerate() {
        let n = hole.len();
        let turn = signed_area(&drawn[k]).signum();
        for i in 0..n {
            let (a, v, b) = (drawn[k][(i + n - 1) % n], drawn[k][i], drawn[k][(i + 1) % n]);
            if !touches(v, outer) && !drawn.iter().enumerate().any(|(j, other)| j != k && touches(v, other)) {
                continue;
            }
            let unit = |p: P| {
                let l = distance(v, p).max(1e-12);
                [(p[0] - v[0]) / l, (p[1] - v[1]) / l]
            };
            let (u, w) = (unit(a), unit(b));
            let bisector = [u[0] + w[0], u[1] + w[1]];
            let l = bisector[0].hypot(bisector[1]);
            if l < 1e-9 {
                continue;
            }
            // at a corner that turns with the ring the bisector points inwards, else outwards
            let step = 0.02 / l * if orient(a, v, b) * turn > 0.0 { 1.0 } else { -1.0 };
            hole[i] = [v[0] + step * bisector[0], v[1] + step * bisector[1]];
        }
    }
}

/// Whether two edges of the outline and its courtyards cross.
fn self_intersects(outer: &[P], holes: &[Vec<P>]) -> bool {
    let edges: Vec<(P, P)> = std::iter::once(outer).chain(holes.iter().map(Vec::as_slice)).flat_map(|r| (0..r.len()).map(move |i| (r[i], r[(i + 1) % r.len()]))).collect();
    let apart = |x: f64, y: f64| (x > 1e-9 && y < -1e-9) || (x < -1e-9 && y > 1e-9);
    edges.iter().enumerate().any(|(i, &(a, b))| edges[i + 1..].iter().any(|&(c, d)| apart(orient(c, d, a), orient(c, d, b)) && apart(orient(a, b, c), orient(a, b, d))))
}

/// The share of the outline's plan area that the building parts cover, sampled.
fn coverage(outline: &[Polygon], parts: &[&Polygon]) -> f64 {
    const N: usize = 48;
    let (mut samples, mut covered) = (0, 0);
    for p in outline {
        let (lo, hi) = bounds(&p.outer);
        let near: Vec<&&Polygon> = parts
            .iter()
            .filter(|q| {
                let (a, b) = bounds(&q.outer);
                a[0] < hi[0] && b[0] > lo[0] && a[1] < hi[1] && b[1] > lo[1]
            })
            .collect();
        for i in 0..N {
            for j in 0..N {
                let s = [lo[0] + (hi[0] - lo[0]) * (i as f64 + 0.5) / N as f64, lo[1] + (hi[1] - lo[1]) * (j as f64 + 0.5) / N as f64];
                let within = |q: &Polygon| point_inside(&q.outer, s) && !q.holes.iter().any(|h| point_inside(h, s));
                if within(p) {
                    samples += 1;
                    covered += near.iter().any(|q| within(q)) as usize;
                }
            }
        }
    }
    covered as f64 / samples.max(1) as f64
}

/// The triangles (counter-clockwise) of a counter-clockwise outline with clockwise courtyards, by
/// ear clipping; None when they do not fill the area.
fn triangulate(outer: &[P], holes: &[Vec<P>]) -> Option<Vec<[P; 3]>> {
    let mut polygon = outer.to_vec();
    let mut holes: Vec<&Vec<P>> = holes.iter().collect();
    holes.sort_by(|a, b| bounds(b).1[0].total_cmp(&bounds(a).1[0]));
    for h in &holes {
        bridge(&mut polygon, h)?;
    }
    let cap = clip(polygon)?;
    let want = signed_area(outer) + holes.iter().map(|h| signed_area(h)).sum::<f64>();
    let got: f64 = cap.iter().map(|t| 0.5 * orient(t[0], t[1], t[2])).sum();
    // the signed sum alone cannot show ears that cross: then a triangle runs the other way
    let upright = cap.iter().all(|t| orient(t[0], t[1], t[2]) > -1e-6);
    (upright && (got - want).abs() <= 1e-6 * want.abs() + 1e-6).then_some(cap)
}

/// Cut a courtyard into the outline: from its rightmost point to a point of the outline it sees.
fn bridge(polygon: &mut Vec<P>, hole: &[P]) -> Option<()> {
    let m = (0..hole.len()).max_by(|&a, &b| hole[a][0].total_cmp(&hole[b][0]))?;
    let from = hole[m];
    let n = polygon.len();
    // the nearest edge towards +x: going up, as the interior is to its left
    let (mut at, mut end) = (f64::INFINITY, None);
    for i in 0..n {
        let (a, b) = (polygon[i], polygon[(i + 1) % n]);
        if a[1] <= from[1] && b[1] >= from[1] && a[1] != b[1] {
            let x = a[0] + (from[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x >= from[0] - 1e-9 && x < at {
                at = x;
                end = Some(if a[0] > b[0] { i } else { (i + 1) % n });
            }
        }
    }
    let end = end?;
    let (hit, p) = ([at, from[1]], polygon[end]);
    // a reflex corner inside the triangle (from, hit, p) hides p: take the one nearest the ray
    let within = |q: P| {
        let s = [orient(from, hit, q), orient(hit, p, q), orient(p, from, q)];
        s.iter().all(|&v| v >= -1e-9) || s.iter().all(|&v| v <= 1e-9)
    };
    let in_corner = |i: usize| {
        let (a, v, b) = (polygon[(i + n - 1) % n], polygon[i], polygon[(i + 1) % n]);
        match orient(a, v, b) > 0.0 {
            true => orient(v, b, from) > 0.0 && orient(a, v, from) > 0.0,
            false => !(orient(v, b, from) <= 0.0 && orient(a, v, from) <= 0.0),
        }
    };
    let slope = |q: P| (q[1] - from[1]).abs().atan2(q[0] - from[0]);
    let hidden = (0..n)
        .filter(|&i| {
            let q = polygon[i];
            let reflex = orient(polygon[(i + n - 1) % n], q, polygon[(i + 1) % n]) <= 0.0;
            reflex && q != p && q[0] >= from[0] && within(q) && in_corner(i)
        })
        .min_by(|&a, &b| slope(polygon[a]).total_cmp(&slope(polygon[b])).then(distance(from, polygon[a]).total_cmp(&distance(from, polygon[b]))));
    // of a point the outline passes twice (an earlier bridge), the pass that faces the courtyard
    let to = hidden.unwrap_or_else(|| (0..n).find(|&i| polygon[i] == p && in_corner(i)).unwrap_or(end));
    let cut: Vec<P> = hole[m..].iter().chain(&hole[..=m]).copied().chain([polygon[to]]).collect();
    polygon.splice(to + 1..to + 1, cut);
    Some(())
}

fn clip(mut v: Vec<P>) -> Option<Vec<[P; 3]>> {
    let mut out = vec![];
    let (mut i, mut tried) = (0, 0);
    while v.len() > 3 {
        let n = v.len();
        i %= n;
        let (a, b, c) = (v[(i + n - 1) % n], v[i], v[(i + 1) % n]);
        let ear = orient(a, b, c) > 1e-9 && !v.iter().any(|&p| p != a && p != b && p != c && orient(a, b, p) >= -1e-9 && orient(b, c, p) >= -1e-9 && orient(c, a, p) >= -1e-9);
        if ear {
            out.push([a, b, c]);
            v.remove(i);
            tried = 0;
            continue;
        }
        i += 1;
        tried += 1;
        if tried > n {
            // no ear: a corner on a straight line (a bridge's) is cut off as a flat triangle
            let j = (0..n).find(|&j| orient(v[(j + n - 1) % n], v[j], v[(j + 1) % n]).abs() <= 1e-9)?;
            out.push([v[(j + n - 1) % n], v[j], v[(j + 1) % n]]);
            v.remove(j);
            tried = 0;
        }
    }
    if v.len() == 3 {
        out.push([v[0], v[1], v[2]]);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use std::collections::HashMap;

    /// Degrees of latitude per metre near 60° north, near enough for test shapes.
    const LAT: f64 = 1.0 / 111_412.0;
    const LON: f64 = 1.0 / 55_800.0;

    /// A way's geometry from metres east and north of (10° E, 60° N).
    fn geom(pts: &[[f64; 2]]) -> Value {
        Value::Array(pts.iter().map(|p| json!({"lat": 60.0 + p[1] * LAT, "lon": 10.0 + p[0] * LON})).collect())
    }

    fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<[f64; 2]> {
        vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]
    }

    fn way(id: u64, pts: &[[f64; 2]], tags: Value) -> Value {
        json!({"type": "way", "id": id, "geometry": geom(pts), "tags": tags})
    }

    fn overpass(elements: Vec<Value>) -> String {
        json!({"version": 0.6, "elements": elements}).to_string()
    }

    fn made(elements: Vec<Value>) -> Built {
        build(&overpass(elements), &Options::default()).unwrap()
    }

    fn all(b: &Built) -> Vec<[V3; 3]> {
        [&b.walls[..], &b.roofs, &b.bottoms].concat()
    }

    /// Every edge is run as often one way as the other: the surface has no holes.
    fn assert_closed(tris: &[[V3; 3]]) {
        let key = |v: V3| v.map(|x| (x * 1000.0).round() as i64);
        let mut edges: HashMap<([i64; 3], [i64; 3]), i64> = HashMap::new();
        for t in tris {
            for i in 0..3 {
                let (a, b) = (key(t[i]), key(t[(i + 1) % 3]));
                let (k, s) = if a < b { ((a, b), 1) } else { ((b, a), -1) };
                *edges.entry(k).or_default() += s;
            }
        }
        assert!(edges.values().all(|&n| n == 0), "open surface");
    }

    /// Outward winding gives a positive volume.
    fn volume(tris: &[[V3; 3]]) -> f64 {
        crate::parts::volume(tris)
    }

    fn area(tris: &[[V3; 3]]) -> f64 {
        tris.iter().map(|t| 0.5 * ((t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) - (t[2][0] - t[0][0]) * (t[1][1] - t[0][1])).abs()).sum()
    }

    fn near(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs()
    }

    #[test]
    fn a_square_becomes_a_closed_box() {
        let b = made(vec![way(1, &rect(0.0, 0.0, 20.0, 10.0), json!({"building": "yes", "height": "15"}))]);
        assert_closed(&all(&b));
        assert!(near(volume(&all(&b)), 20.0 * 10.0 * 15.0, 0.01), "{}", volume(&all(&b)));
        assert_eq!((b.walls.len(), b.roofs.len(), b.bottoms.len()), (8, 2, 2));
        let r = &b.report;
        assert_eq!((r.buildings, r.height_from), (1, HeightSources { height: 1, levels: 0, default: 0 }));
        // x east, y north about the middle, the ground at z = 0
        assert!(near(r.max_m[0] - r.min_m[0], 20.0, 0.01) && near(r.max_m[1] - r.min_m[1], 10.0, 0.01), "{r:?}");
        assert!((r.max_m[0] + r.min_m[0]).abs() < 0.01 && (r.max_m[1] + r.min_m[1]).abs() < 0.01, "{r:?}");
        assert_eq!((r.min_m[2], r.max_m[2], r.tallest_m, r.turned_deg), (0.0, 15.0, 15.0, 0.0));
        assert!((r.origin_lon_lat[0] - (10.0 + 10.0 * LON)).abs() < 1e-7 && (r.origin_lon_lat[1] - (60.0 + 5.0 * LAT)).abs() < 1e-7);
    }

    #[test]
    fn an_l_shape_is_triangulated() {
        // clockwise on the map, with a point in the middle of a side
        let l = [[0.0, 0.0], [0.0, 30.0], [10.0, 30.0], [10.0, 10.0], [30.0, 10.0], [30.0, 0.0], [15.0, 0.0], [0.0, 0.0]];
        let b = made(vec![way(1, &l, json!({"building": "yes", "height": "10"}))]);
        assert_closed(&all(&b));
        assert!(near(volume(&all(&b)), 500.0 * 10.0, 0.01), "{}", volume(&all(&b)));
        assert!(near(area(&b.roofs), 500.0, 0.01));
    }

    #[test]
    fn a_courtyard_is_a_hole() {
        let outer = rect(0.0, 0.0, 40.0, 40.0);
        let inner = rect(10.0, 10.0, 30.0, 30.0);
        let relation = json!({"type": "relation", "id": 7, "tags": {"type": "multipolygon", "building": "yes", "height": "12"},
            "members": [{"type": "way", "ref": 1, "role": "outer", "geometry": geom(&outer)}, {"type": "way", "ref": 2, "role": "inner", "geometry": geom(&inner)}]});
        // the outer way tagged on its own as well counts once
        let b = made(vec![relation, way(1, &outer, json!({"building": "yes", "height": "12"}))]);
        assert_closed(&all(&b));
        assert!(near(volume(&all(&b)), (1600.0 - 400.0) * 12.0, 0.01), "{}", volume(&all(&b)));
        assert_eq!(b.report.buildings, 1);
        let ring = |pts: &[[f64; 2]]| pts.iter().map(|p| json!([10.0 + p[0] * LON, 60.0 + p[1] * LAT])).collect::<Vec<_>>();
        let gj = json!({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"building": "yes", "height": 12},
            "geometry": {"type": "Polygon", "coordinates": [ring(&outer), ring(&inner)]}}]});
        let g = build(&gj.to_string(), &Options::default()).unwrap();
        assert_closed(&all(&g));
        assert!(near(volume(&all(&g)), 1200.0 * 12.0, 0.01), "{}", volume(&all(&g)));
    }

    #[test]
    fn a_multipolygon_makes_each_outer() {
        let ring = |pts: &[[f64; 2]]| pts.iter().map(|p| json!([10.0 + p[0] * LON, 60.0 + p[1] * LAT])).collect::<Vec<_>>();
        // no building tags anywhere: every polygon is one
        let gj = json!({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": null,
            "geometry": {"type": "MultiPolygon", "coordinates": [[ring(&rect(0.0, 0.0, 10.0, 10.0))], [ring(&rect(20.0, 0.0, 30.0, 10.0))]]}},
            {"type": "Feature", "properties": {}, "geometry": {"type": "Point", "coordinates": [10.0, 60.0]}}]});
        let b = build(&gj.to_string(), &Options::default()).unwrap();
        assert!(near(volume(&all(&b)), 2.0 * 100.0 * DEFAULT_HEIGHT, 0.01));
        assert_eq!((b.report.buildings, b.report.height_from.default), (1, 1));
    }

    #[test]
    fn an_outer_ring_split_over_ways_is_joined() {
        let m = |role: &str, id: u64, pts: &[[f64; 2]]| json!({"type": "way", "ref": id, "role": role, "geometry": geom(pts)});
        // two halves of one ring, the second given the other way round
        let relation = json!({"type": "relation", "id": 7, "tags": {"type": "multipolygon", "building": "yes", "height": "10"},
            "members": [m("outer", 1, &[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0]]), m("outer", 2, &[[0.0, 0.0], [0.0, 20.0], [20.0, 20.0]])]});
        let b = made(vec![relation]);
        assert_closed(&all(&b));
        assert!(near(volume(&all(&b)), 4000.0, 0.01), "{}", volume(&all(&b)));
    }

    #[test]
    fn parts_replace_the_outline() {
        let b = made(vec![
            way(1, &rect(0.0, 0.0, 20.0, 10.0), json!({"building": "office", "height": "90"})),
            way(2, &rect(0.0, 0.0, 10.0, 10.0), json!({"building:part": "yes", "height": "30"})),
            way(3, &rect(10.0, 0.0, 20.0, 10.0), json!({"building:part": "yes", "height": "60"})),
        ]);
        assert!(near(volume(&all(&b)), 100.0 * 30.0 + 100.0 * 60.0, 0.01), "{}", volume(&all(&b)));
        let r = &b.report;
        assert_eq!((r.buildings, r.building_parts, r.outlines_replaced, r.outlines_kept_with_parts, r.tallest_m), (2, 2, 1, 0, 60.0));
    }

    #[test]
    fn a_small_part_keeps_the_outline() {
        let b = made(vec![
            way(1, &rect(0.0, 0.0, 40.0, 40.0), json!({"building": "mosque", "height": "10"})),
            way(2, &rect(0.0, 0.0, 4.0, 4.0), json!({"building:part": "yes", "height": "30"})),
        ]);
        assert_eq!((b.report.buildings, b.report.outlines_replaced, b.report.outlines_kept_with_parts), (2, 0, 1));
        assert!(near(volume(&all(&b)), 16000.0 + 480.0, 0.01));
    }

    #[test]
    fn heights_and_their_sources() {
        let h = |tags: Value| {
            let b = made(vec![way(1, &rect(0.0, 0.0, 10.0, 10.0), tags)]);
            (b.report.max_m[2], b.report.height_from, b.report.several_heights)
        };
        let from = |height, levels, default| HeightSources { height, levels, default };
        assert_eq!(h(json!({"building": "yes", "height": "80 m", "building:levels": "3"})), (80.0, from(1, 0, 0), 0));
        assert_eq!(h(json!({"building": "yes", "height": "12,5"})), (12.5, from(1, 0, 0), 0));
        assert_eq!(h(json!({"building": "yes", "height": "30;60"})), (60.0, from(1, 0, 0), 1));
        assert!((h(json!({"building": "yes", "height": "100'"})).0 - 30.48).abs() < 1e-9);
        assert_eq!(h(json!({"building": "yes", "building:levels": "8"})), (24.0, from(0, 1, 0), 0));
        assert_eq!(h(json!({"building": "yes", "height": "tall", "building:levels": "2"})), (6.0, from(0, 1, 0), 0));
        assert_eq!(h(json!({"building": "yes", "building:levels": "0"})), (10.0, from(0, 0, 1), 0));
        assert_eq!(h(json!({"building": "yes"})), (10.0, from(0, 0, 1), 0));
        let other = Options { default_height: 7.0, level_height: 4.0, ..Default::default() };
        let text = overpass(vec![way(1, &rect(0.0, 0.0, 10.0, 10.0), json!({"building": "yes", "building:levels": "2"}))]);
        assert_eq!(build(&text, &other).unwrap().report.max_m[2], 8.0);
    }

    #[test]
    fn min_height_raises_the_bottom() {
        let b = made(vec![way(1, &rect(0.0, 0.0, 10.0, 10.0), json!({"building:part": "yes", "height": "40", "min_height": "30"}))]);
        assert_eq!((b.report.min_m[2], b.report.max_m[2]), (30.0, 40.0));
        let b = made(vec![way(1, &rect(0.0, 0.0, 10.0, 10.0), json!({"building:part": "yes", "building:levels": "8", "building:min_level": "7"}))]);
        assert_eq!((b.report.min_m[2], b.report.max_m[2]), (21.0, 24.0));
        // a raised part that says no height is one level thick
        let b = made(vec![way(1, &rect(0.0, 0.0, 10.0, 10.0), json!({"building:part": "yes", "min_height": "25"}))]);
        assert_eq!((b.report.min_m[2], b.report.max_m[2]), (25.0, 28.0));
    }

    #[test]
    fn what_is_no_solid_building_is_left_out() {
        let sq = rect(0.0, 0.0, 10.0, 10.0);
        let b = made(vec![
            way(1, &sq, json!({"building": "yes"})),
            way(2, &rect(20.0, 0.0, 30.0, 10.0), json!({"building": "roof", "height": "4"})),
            way(3, &rect(40.0, 0.0, 50.0, 10.0), json!({"building": "yes", "location": "underground"})),
            way(4, &rect(60.0, 0.0, 70.0, 10.0), json!({"building": "no"})),
            way(5, &rect(80.0, 0.0, 90.0, 10.0), json!({"highway": "footway"})),
            way(6, &rect(100.0, 0.0, 110.0, 10.0), json!({"building": "yes", "height": "5", "min_height": "5"})),
            // a roof slab held up high is a solid
            way(7, &rect(120.0, 0.0, 130.0, 10.0), json!({"building:part": "roof", "height": "12", "min_height": "11"})),
        ]);
        assert_eq!(b.report.buildings, 2);
        assert_eq!(b.report.left_out.values().sum::<usize>(), 3, "{:?}", b.report.left_out);
    }

    #[test]
    fn crop_in_degrees_and_metres() {
        let text = overpass(vec![
            way(1, &rect(0.0, 0.0, 10.0, 10.0), json!({"building": "yes"})),
            way(2, &rect(500.0, 0.0, 510.0, 10.0), json!({"building": "yes"})),
        ]);
        let crop = |c| build(&text, &Options { crop: Some(c), ..Default::default() });
        // metres are from the whole file's middle, x = 255 m
        let east = crop(Crop::Metres([0.0, -50.0, 300.0, 50.0])).unwrap();
        assert_eq!((east.report.buildings, east.report.left_out["outside the crop"]), (1, 1));
        assert!(near(east.report.min_m[0], 245.0, 0.01), "{:?}", east.report);
        let west = crop(Crop::Degrees([9.999, 59.999, 10.0 + 100.0 * LON, 60.001])).unwrap();
        assert!(near(west.report.min_m[0], -255.0, 0.01), "{:?}", west.report);
        assert!(crop(Crop::Metres([1000.0, 0.0, 1100.0, 10.0])).unwrap_err().contains("crop"));
        assert!(crop(Crop::Metres([10.0, 0.0, -10.0, 10.0])).unwrap_err().contains("crop"));
    }

    #[test]
    fn wind_from_south_west_turns_the_model_so_the_wind_runs_along_x() {
        // a building 100 m to the north-east of another: downwind of it in a south-westerly
        let d = 100.0 / 2f64.sqrt();
        let text = overpass(vec![
            way(1, &rect(0.0, 0.0, 10.0, 10.0), json!({"building": "yes", "height": "5"})),
            way(2, &rect(d, d, d + 10.0, d + 10.0), json!({"building": "yes", "height": "50"})),
        ]);
        let b = build(&text, &Options { wind_from: Some(225.0), ..Default::default() }).unwrap();
        let r = &b.report;
        assert!((r.turned_deg + 45.0).abs() < 1e-9, "{}", r.turned_deg);
        let s = 0.5f64.sqrt();
        assert!((r.east_in_model[0] - s).abs() < 1e-9 && (r.east_in_model[1] + s).abs() < 1e-9, "{:?}", r.east_in_model);
        assert!((r.north_in_model[0] - s).abs() < 1e-9 && (r.north_in_model[1] - s).abs() < 1e-9);
        // the tall one is downwind: at larger x, level with the low one in y
        let (mut tall, mut low) = (vec![], vec![]);
        for t in &b.roofs {
            for v in t {
                (if v[2] > 10.0 { &mut tall } else { &mut low }).push(*v);
            }
        }
        let mid = |v: &[V3], a: usize| v.iter().map(|p| p[a]).sum::<f64>() / v.len() as f64;
        assert!(near(mid(&tall, 0) - mid(&low, 0), 100.0, 0.02), "{}", mid(&tall, 0) - mid(&low, 0));
        assert!((mid(&tall, 1) - mid(&low, 1)).abs() < 1.0);
        assert_closed(&all(&b));
        assert!(near(volume(&all(&b)), 500.0 + 5000.0, 0.01));
        // from the west nothing turns
        let b = build(&text, &Options { wind_from: Some(270.0), ..Default::default() }).unwrap();
        assert!(b.report.turned_deg.abs() < 1e-9);
        assert!(build(&text, &Options { wind_from: Some(f64::NAN), ..Default::default() }).is_err());
    }

    #[test]
    fn bad_outlines_are_skipped_not_fatal() {
        let bowtie = [[0.0, 0.0], [10.0, 10.0], [10.0, 0.0], [0.0, 10.0], [0.0, 0.0]];
        let line = [[20.0, 0.0], [30.0, 0.0], [40.0, 0.0], [20.0, 0.0]];
        let open = [[50.0, 0.0], [60.0, 0.0], [60.0, 10.0]];
        let b = made(vec![
            way(1, &bowtie, json!({"building": "yes"})),
            way(2, &line, json!({"building": "yes"})),
            way(3, &open, json!({"building": "yes"})),
            way(4, &rect(70.0, 0.0, 80.0, 10.0), json!({"building": "yes"})),
        ]);
        assert_eq!(b.report.buildings, 1);
        assert_eq!(b.report.left_out.values().sum::<usize>(), 3, "{:?}", b.report.left_out);
    }

    #[test]
    fn garbage_is_an_error() {
        let e = |t: &str| build(t, &Options::default()).unwrap_err();
        assert!(e("<html>").contains("not JSON"));
        assert!(e("{\"a\": 1}").contains("Overpass"));
        assert!(e(&overpass(vec![])).contains("no building"));
        let no_geom = json!({"type": "way", "id": 1, "nodes": [1, 2, 3], "tags": {"building": "yes"}});
        assert!(e(&overpass(vec![no_geom])).contains("out geom"));
        let gj = json!({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {},
            "geometry": {"type": "Polygon", "coordinates": [[[597000.0, 6643000.0], [597010.0, 6643000.0], [597010.0, 6643010.0]]]}}]});
        assert!(e(&gj.to_string()).contains("WGS 84"));
    }

    #[test]
    fn a_courtyard_touching_the_outline_stays_open() {
        let ring = |pts: &[[f64; 2]]| pts.iter().chain(pts.first()).map(|p| json!([10.0 + p[0] * LON, 60.0 + p[1] * LAT])).collect::<Vec<_>>();
        let one = |outer: &[[f64; 2]], inner: &[[f64; 2]]| {
            let gj = json!({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"building": "yes", "height": 10},
                "geometry": {"type": "Polygon", "coordinates": [ring(outer), ring(inner)]}}]});
            build(&gj.to_string(), &Options::default()).unwrap()
        };
        // at a corner of both, and at a notch of the outline
        let corner = one(&[[0.0, 0.0], [40.0, 0.0], [40.0, 40.0], [0.0, 40.0]], &[[0.0, 0.0], [20.0, 10.0], [10.0, 20.0]]);
        let notch = one(&[[0.0, 0.0], [30.0, 0.0], [30.0, 10.0], [40.0, 10.0], [40.0, 30.0], [0.0, 30.0]], &[[30.0, 10.0], [20.0, 10.0], [20.0, 20.0], [30.0, 20.0]]);
        for (b, want) in [(corner, 1600.0 - 150.0), (notch, 1100.0 - 100.0)] {
            assert!(b.report.left_out.is_empty(), "{:?}", b.report.left_out);
            // no triangle of the roof runs the wrong way, so none lies over the courtyard
            assert!(b.roofs.iter().all(|t| (t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) - (t[2][0] - t[0][0]) * (t[1][1] - t[0][1]) > -1e-6), "{:?}", b.roofs);
            assert!(near(area(&b.roofs), want, 0.003), "{} {want}", area(&b.roofs));
            assert_closed(&all(&b));
        }
    }

    #[test]
    fn a_courtyard_goes_to_the_ring_that_holds_it_closest() {
        // a block with a courtyard, and in the courtyard a block with a courtyard of its own
        let member = |role: &str, a: f64, b: f64| json!({"type": "way", "role": role, "geometry": geom(&rect(a, a, b, b))});
        let big = [member("outer", 0.0, 100.0), member("inner", 10.0, 90.0)];
        let small = [member("outer", 30.0, 70.0), member("inner", 40.0, 60.0)];
        for members in [[&big[..], &small[..]].concat(), [&small[..], &big[..]].concat()] {
            let b = made(vec![json!({"type": "relation", "id": 1, "tags": {"type": "multipolygon", "building": "yes", "height": "10"}, "members": members})]);
            assert!(b.report.left_out.is_empty(), "{:?}", b.report.left_out);
            assert!(near(volume(&all(&b)), (10_000.0 - 6400.0 + 1600.0 - 400.0) * 10.0, 0.01), "{}", volume(&all(&b)));
        }
    }

    #[test]
    fn an_outline_with_too_many_points_is_left_out() {
        let n = 5000;
        let mut round: Vec<[f64; 2]> = (0..n).map(|i| std::f64::consts::TAU * i as f64 / n as f64).map(|a| [50.0 * a.cos(), 50.0 * a.sin()]).collect();
        round.push(round[0]);
        let b = made(vec![way(1, &round, json!({"building": "yes"})), way(2, &rect(70.0, 0.0, 80.0, 10.0), json!({"building": "yes"}))]);
        assert_eq!(b.report.buildings, 1);
        assert!(b.report.left_out.keys().any(|k| k.contains("points")), "{:?}", b.report.left_out);
    }
}
