// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a study of the wind comfort round the buildings of a case runs ([`fluidcraft_case::wind_comfort`]): the
//! wind from each direction on the case turned on a [`Turntable`], measured at the same places on the ground, and
//! what it is like to be there when the winds of all the directions are put together.

use crate::case::{Case, Scene, SceneKind};
use crate::geometry::{Grid, Shape, V3};
use crate::turntable::Turntable;
use fluidcraft_case::scene::{ColorBy, ColorScaleSpec, Displayer, FieldRef, FieldScene, RangeSpec, Shape as Drawn, View};
use fluidcraft_case::setup::turned_by;
use fluidcraft_case::units::{range, In};
use fluidcraft_case::wind::WindProfile;
use fluidcraft_case::wind_comfort::{at_bearing, bearings, gust_equivalent, round_up, GroundMap, PointWind, WindComfort, WindStandard};
use std::collections::HashMap;

/// The points along the longer side of a map that says no spacing: at most this many.
const POINTS_ALONG: f64 = 150.0;

/// What a study of a case's wind comfort runs.
#[derive(Clone, Debug)]
pub struct WindPlan {
    pub settings: WindComfort,
    /// The wind of the inlet, over the ground at its height in the domain.
    pub wind: WindProfile,
    /// Its speed at the profile's reference height, m/s.
    pub speed: f64,
    /// Whether its gusts are in a turbulence model, and not in the flow itself.
    pub modelled: bool,
    /// The bearing the y axis of the case points to, degrees clockwise from north.
    pub y_axis: f64,
    /// The bearings the wind comes from.
    pub bearings: Vec<f64>,
    pub map: GroundMap,
    /// The height of the ground in the domain, m.
    pub ground: f64,
    /// The heights above the ground the wind is measured at, m: those of every standard, so that another standard
    /// asks for no other run, or the one the settings say.
    pub heights: Vec<f64>,
    /// For each height, whether each point of the map is in a building.
    pub inside: Vec<Vec<bool>>,
    /// The parts' surfaces as they stand in the case, m.
    pub surface: Vec<[V3; 3]>,
    table: Turntable,
}

impl WindPlan {
    /// The plan of the study `settings` says, on `case`. The parts are made once, to see where they stand.
    pub fn new(case: &Case, settings: &WindComfort) -> Result<WindPlan, String> {
        if let Some(p) = settings.problem() {
            return Err(p);
        }
        let table = Turntable::new(case)?;
        let case = table.case();
        let faces = case.tunnel_faces();
        let wind = faces.free_wind.ok_or(
            "the inlet has the same wind at every height: give it the wind over the land the buildings stand in (boundary.wind on the inlet, \
             with the roughness length of the land)",
        )?;
        if faces.free_stream[1].abs() + faces.free_stream[2].abs() > 1e-6 * faces.free_stream[0].abs() || faces.free_stream[0] <= 0.0 {
            return Err("the wind must come in along +X: the study turns the buildings, not the wind (boundary.set on the inlet)".into());
        }
        // (as the inlet says where its wind comes from)
        let y_axis = settings.y_axis.or_else(|| crate::site::turned(case)).unwrap_or(0.0).rem_euclid(360.0);
        let bearings = bearings(settings.directions);

        // the domain round the parts turned for each direction
        let region = case.setup.regions.get(0).ok_or("the case has no region")?;
        let rooms: Vec<(V3, V3)> = bearings
            .iter()
            .map(|b| {
                let (lo, hi) = table.bounds(turn(*b, y_axis));
                let e = case.shown_domain(region, Some([0, 1, 2].map(|a| hi[a] - lo[a]))).metres([0, 1, 2].map(|a| hi[a] - lo[a]));
                ([0, 1, 2].map(|a| lo[a] - e[a][0]), [0, 1, 2].map(|a| hi[a] + e[a][1]))
            })
            .collect();
        let (lo, hi) = table.bounds(0.0);
        let ground = match wind.ground {
            Some(g) => g,
            None => {
                let floors = rooms.iter().map(|r| r.0[2]);
                let (low, high) = floors.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), z| (a.min(z), b.max(z)));
                if high - low > 1e-3 * (hi[2] - lo[2]) {
                    return Err(format!(
                        "the ground is the bottom of the domain, {} below the buildings as they turn: put it at their feet (region.set, domain z_min 0)",
                        range(lo[2] - high, "to", lo[2] - low, "m", |x| format!("{x:.1}"))
                    ));
                }
                low
            }
        };
        let tall = hi[2] - ground;
        let heights = heights(settings.height());
        let over = heights.iter().fold(ground, |m, h| m.max(ground + h));
        if tall <= 0.0 || over >= rooms.iter().fold(f64::INFINITY, |m, r| m.min(r.1[2])) {
            return Err(format!(
                "the points {} above the ground at {ground:.2} are over the domain: check the height of the ground in the inlet's wind (boundary.wind)",
                In(settings.height(), "m"),
                ground = In(ground, "m")
            ));
        }

        // how far the box of the map is inside the domain, the least over the directions, and which has it
        let room_for = |[x0, y0, x1, y1]: [f64; 4]| {
            let left = |(b, (lo, hi)): (&f64, &(V3, V3))| {
                let corners = [[x0, y0, 0.0], [x1, y0, 0.0], [x0, y1, 0.0], [x1, y1, 0.0]].map(|p| turned_by(p, turn(*b, y_axis)));
                let inside = corners.iter().flat_map(|p| [0, 1].map(|a| (p[a] - lo[a]).min(hi[a] - p[a]))).fold(f64::INFINITY, f64::min);
                (inside, *b)
            };
            bearings.iter().zip(&rooms).map(left).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap_or((f64::INFINITY, 0.0))
        };
        let around = |m: f64| [lo[0] - m, lo[1] - m, hi[0] + m, hi[1] + m];
        let area = match settings.area {
            Some(a) => a,
            // as far to each side as the tallest building is high, or as the domain has room for
            None => (0..=20).map(|i| around(tall * (1.0 - 0.05 * f64::from(i)))).find(|a| room_for(*a).0 >= 0.0).unwrap_or(around(0.0)),
        };
        let (room, from) = room_for(area);
        if room < 0.0 {
            return Err(format!("the map reaches {:.1} outside the domain when the wind comes from {from:.0}°: give the domain more room round the buildings (region.set), or make the area smaller", In(-room, "m")));
        }
        let spacing = settings.spacing.unwrap_or_else(|| round_up((area[2] - area[0]).max(area[3] - area[1]) / POINTS_ALONG));
        let map = GroundMap::over(area, spacing)?;

        // which points are in the parts, and the parts' surfaces
        let mesh = crate::parts::surface(&case.tunnel.parts, std::path::Path::new("."))?.mesh();
        let inside = heights.iter().map(|h| {
            let grid = Grid::new([map.count[0], map.count[1], 1], [map.first[0], map.first[1], ground + h], map.spacing);
            let mut v = vec![false; map.len()];
            mesh.voxelize(&grid).into_iter().for_each(|i| v[i] = true);
            v
        });
        Ok(WindPlan { inside: inside.collect(), surface: mesh.tris, settings: settings.clone(), wind: wind.over(ground), speed: faces.free_stream[0], modelled: case.solver.method.is_fv(), y_axis, bearings, map, ground, heights, table })
    }

    /// The case as it runs when the wind comes from `bearing`: turned, without studies of its own and without the
    /// meshes made for it as it stands.
    pub fn case(&self, bearing: f64) -> Case {
        let mut c = self.table.at(turn(bearing, self.y_axis));
        c.wind_comfort = None;
        c.study = Default::default();
        c.meshes.0.iter_mut().for_each(|m| m.generated = None);
        c
    }

    /// What the case of `bearing` shows of its flow first: the speed of the wind at the height it is judged at, seen
    /// from above and the way round the map is, whichever way the case has been turned.
    pub fn scene(&self, bearing: f64) -> Scene {
        let (from, to) = (self.map.point(0), self.map.point(self.map.len() - 1));
        let height = self.level(&self.settings).map_or(self.heights[0], |i| self.heights[i]);
        let by = turn(bearing, self.y_axis);
        let middle = turned_by([0.5 * (from[0] + to[0]), 0.5 * (from[1] + to[1]), self.ground + height], by);
        let speed = ColorBy::Field { field: FieldRef::new("Velocity"), scale: ColorScaleSpec { range: RangeSpec::Visible, ..Default::default() } };
        let displayers = vec![
            Displayer::new("Buildings", Drawn::Surfaces { names: vec![] }, ColorBy::Solid { rgb: [0.75; 3] }),
            Displayer::new("Where people walk", Drawn::Section { origin: middle, normal: [0.0, 0.0, 1.0] }, speed),
        ];
        // far enough away for all of the map
        let away = 2.1 * (to[0] - from[0]).max(to[1] - from[1]);
        let view = View::Custom { eye: [middle[0], middle[1], middle[2] + away], target: middle, up: turned_by([0.0, 1.0, 0.0], by) };
        Scene::new("Wind where people walk", SceneKind::Field(FieldScene { displayers, view, outline: false, axes: true, ..Default::default() }))
    }

    /// Where the wind is measured in [`WindPlan::case`], m: the points of the map at the first height, then at the
    /// next.
    pub fn points(&self, bearing: f64) -> Vec<V3> {
        let t = turn(bearing, self.y_axis);
        let at = |h: &f64| {
            let z = self.ground + h;
            (0..self.map.len()).map(move |i| turned_by([self.map.point(i)[0], self.map.point(i)[1], z], t))
        };
        self.heights.iter().flat_map(at).collect()
    }

    /// The box round the parts as they stand when the wind comes from `bearing`, from corner to corner, m.
    pub fn bounds(&self, bearing: f64) -> (V3, V3) {
        self.table.bounds(turn(bearing, self.y_axis))
    }

    /// The wind at each point of the map, at each height, for 1 m/s at the inlet's reference height, from the `speeds`
    /// (m/s) measured at [`WindPlan::points`]. None in the buildings, and where nothing was measured. A point beside a
    /// building that the mesh has in it takes the wind of the points round it.
    pub fn shares(&self, speeds: &[f32]) -> Vec<Vec<Option<f32>>> {
        assert_eq!(speeds.len(), self.map.len() * self.heights.len(), "one speed for each point at each height");
        speeds.chunks(self.map.len()).zip(&self.inside).map(|(speeds, inside)| self.shares_at(speeds, inside)).collect()
    }

    fn shares_at(&self, speeds: &[f32], inside: &[bool]) -> Vec<Option<f32>> {
        let k = 1.0 / self.speed as f32;
        let own = |i: usize| (!inside[i]).then(|| speeds[i] * k).filter(|v| v.is_finite());
        let [nx, ny] = self.map.count;
        (0..self.map.len())
            .map(|i| {
                if inside[i] {
                    return None;
                }
                own(i).or_else(|| {
                    let (x, y) = (i % nx, i / nx);
                    let near = (y.saturating_sub(1)..=(y + 1).min(ny - 1)).flat_map(|b| (x.saturating_sub(1)..=(x + 1).min(nx - 1)).map(move |a| b * nx + a));
                    let (sum, n) = near.filter_map(own).fold((0.0, 0u8), |(s, n), v| (s + v, n + 1));
                    (n > 0).then(|| sum / f32::from(n))
                })
            })
            .collect()
    }

    /// The buildings where the height `level` cuts them, as closed lines in the axes of the map, m.
    pub fn buildings(&self, level: usize) -> Vec<Vec<[f64; 2]>> {
        cut(&self.surface, self.ground + self.heights[level])
    }

    /// Which of the heights is the one `settings` ask for.
    pub fn level(&self, settings: &WindComfort) -> Result<usize, String> {
        let h = settings.height();
        self.heights.iter().position(|x| (x - h).abs() < 1e-9).ok_or_else(|| format!("the wind was not measured {h} above the ground", h = In(h, "m")))
    }

    /// What it is like at each point of the map: `shares` are those of [`WindPlan::shares`] for each of the bearings,
    /// `settings` say the standard, its height and the wind of the place. None where the wind of a direction is not
    /// known. Err without the wind of the place.
    pub fn judge(&self, settings: &WindComfort, shares: &[&[Vec<Option<f32>>]]) -> Result<Vec<Option<PointWind>>, String> {
        use rayon::prelude::*;
        let climate = settings.climate.as_ref().ok_or("the study has no wind climate of the place: read one from measured hours or give it as a table (wind_comfort.climate)")?;
        if let Some(p) = climate.problem() {
            return Err(p);
        }
        assert_eq!(shares.len(), self.bearings.len(), "one wind for each bearing");
        let level = self.level(settings)?;
        let site = climate.at_site(&self.wind);
        let judge = |i: usize| {
            let there = wind_at(shares, level, i)?;
            Some(climate.judge(settings.standard, |from| site * at_bearing(&there, from)))
        };
        Ok((0..self.map.len()).into_par_iter().map(judge).collect())
    }

    /// The bearing most of the hard wind at point `i` comes from: that above the speed the calmest class goes by.
    pub fn mostly_from(&self, settings: &WindComfort, shares: &[&[Vec<Option<f32>>]], i: usize) -> Option<f64> {
        let climate = settings.climate.as_ref()?;
        let there = wind_at(shares, self.level(settings).ok()?, i)?;
        let site = climate.at_site(&self.wind);
        climate.mostly_from(settings.standard.classes()[0].speed, |from| site * at_bearing(&there, from))
    }

    /// What it would be like on the open land without the buildings, by `settings`.
    pub fn open_land(&self, settings: &WindComfort) -> Option<PointWind> {
        let climate = settings.climate.as_ref().filter(|c| c.problem().is_none())?;
        let (site, mean) = (climate.at_site(&self.wind), self.wind.speed(1.0, self.ground + settings.height()));
        let there = if settings.counts_gusts() { mean.max(gust_equivalent(mean, self.swings(settings.height()))) } else { mean };
        let p = climate.judge(settings.standard, |_| site * there);
        Some(PointWind { mean: climate.mean_at(|_| site * mean), ..p })
    }

    /// The standard deviation of the wind that comes in, `height` m above the ground, for 1 m/s at its reference height:
    /// what the solver has of it.
    fn swings(&self, height: f64) -> f64 {
        match self.wind.gusts {
            _ if self.modelled => self.wind.intensity(),
            Some(g) => g.of(&self.wind, 1.0).along_at(height),
            None => 0.0,
        }
    }
}

/// The wind at point `i` of the height `level` from each of the directions, of the `shares` of [`WindPlan::judge`];
/// None when one is not known.
fn wind_at(shares: &[&[Vec<Option<f32>>]], level: usize, i: usize) -> Option<Vec<f64>> {
    shares.iter().map(|s| s[level][i].map(f64::from)).collect()
}

/// The closed lines a level plane at `z` cuts a surface of triangles along, with what the surface holds on their left
/// (a hole runs the other way round). A surface with gaps gives lines that are closed over the gap.
fn cut(tris: &[[V3; 3]], z: f64) -> Vec<Vec<[f64; 2]>> {
    // a corner in the plane counts as above it, so every line goes through the sides of triangles
    let above = |p: &V3| p[2] >= z;
    type Side = [[u64; 3]; 2];
    let side = |a: &V3, b: &V3| -> (Side, [f64; 2]) {
        // (the same place from the triangle on the other side)
        let bits = |p: &V3| p.map(|v| (v + 0.0).to_bits());
        let (a, b) = if bits(a) < bits(b) { (a, b) } else { (b, a) };
        let t = (z - a[2]) / (b[2] - a[2]);
        ([bits(a), bits(b)], [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])])
    };
    // each triangle in the plane's way gives a piece, from the side that comes down to the side that goes up: the place
    // it starts at, the side it ends at, and whether a line has it
    let mut from: HashMap<Side, Vec<usize>> = HashMap::new();
    let mut pieces: Vec<([f64; 2], Side, bool)> = vec![];
    for t in tris {
        let up = (0..3).find(|i| !above(&t[*i]) && above(&t[(i + 1) % 3]));
        let down = (0..3).find(|i| above(&t[*i]) && !above(&t[(i + 1) % 3]));
        if let (Some(u), Some(d)) = (up, down) {
            let ((start, p), (end, _)) = (side(&t[d], &t[(d + 1) % 3]), side(&t[u], &t[(u + 1) % 3]));
            from.entry(start).or_default().push(pieces.len());
            pieces.push((p, end, false));
        }
    }
    let mut lines = vec![];
    for first in 0..pieces.len() {
        let mut line = vec![];
        let mut next = Some(first);
        while let Some(i) = next.filter(|i| !pieces[*i].2) {
            pieces[i].2 = true;
            line.push(pieces[i].0);
            next = from.get(&pieces[i].1).and_then(|v| v.iter().copied().find(|j| !pieces[*j].2));
        }
        // corners on a straight line say nothing
        let n = line.len();
        let turns = |i: usize| {
            let [a, b, c]: [[f64; 2]; 3] = [line[(i + n - 1) % n], line[i], line[(i + 1) % n]];
            let [u, v] = [[b[0] - a[0], b[1] - a[1]], [c[0] - b[0], c[1] - b[1]]];
            (u[0] * v[1] - u[1] * v[0]).abs() > 1e-9 * (u[0].hypot(u[1]) * v[0].hypot(v[1])).max(1e-300) || u[0] * v[0] + u[1] * v[1] < 0.0
        };
        let bent: Vec<[f64; 2]> = (0..n).filter(|i| turns(*i)).map(|i| line[i]).collect();
        if bent.len() > 2 {
            lines.push(bent);
        }
    }
    lines
}

/// The heights to measure at when `wanted` is asked for: those of all the standards when it is one of them.
fn heights(wanted: f64) -> Vec<f64> {
    let mut v: Vec<f64> = WindStandard::ALL.iter().map(|s| s.height()).collect();
    v.sort_by(f64::total_cmp);
    v.dedup();
    if v.iter().any(|h| (h - wanted).abs() < 1e-9) {
        v
    } else {
        vec![wanted]
    }
}

/// How far a case whose y axis points to `y_axis` is turned for the wind from `bearing` to blow along +X, degrees
/// from −180 (not itself) to 180.
pub fn turn(bearing: f64, y_axis: f64) -> f64 {
    let t = (bearing - y_axis + 90.0).rem_euclid(360.0);
    if t > 180.0 {
        t - 360.0
    } else {
        t
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parts::{Part, PartSource, Placement};
    use fluidcraft_case::setup::{BoundaryKind, Domain, DomainUnit, Frame, SetupEdit};
    use fluidcraft_case::wind_comfort::{WindClimate, WindSector};

    const LAND: WindProfile = WindProfile { reference_height: 10.0, roughness_length: 0.3, ground: None, gusts: None };

    fn cuboid(name: &str, size: V3, at: V3) -> Part {
        let placement = Placement { translate: at, ..Placement::default() };
        Part { name: name.into(), source: PartSource::Box { size }, placement, surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() }
    }

    /// A wind of 8 m/s at 10 m over the land, round `parts` that stand on the ground, with `room` m on every side.
    fn windy(parts: Vec<Part>, room: f64) -> Case {
        let mut c = Case::default();
        c.tunnel.speed = 8.0;
        c.tunnel.parts = parts;
        c.sync_setup();
        let ground = "Tunnel sides \u{2212}Z";
        c.setup.apply(SetupEdit::SplitBoundary { region: "Tunnel".into(), name: "Tunnel sides".into() }).unwrap();
        c.setup.apply(SetupEdit::SetBoundary { region: "Tunnel".into(), name: ground.into(), kind: Some(BoundaryKind::Wall { slip: false }), surfaces: None, damping: None }).unwrap();
        c.setup.apply(SetupEdit::SetBoundaryWind { region: "Tunnel".into(), name: "Inlet".into(), wind: Some(LAND) }).unwrap();
        let domain = Domain { unit: DomainUnit::Metres, ..Domain::part_lengths([room, room, room, room, 0.0, room]) };
        c.setup.apply(SetupEdit::SetRegion { name: "Tunnel".into(), physics: None, domain: Some(domain) }).unwrap();
        c
    }

    /// A tower of 10 × 20 × 30 m at the origin and a low hall 20 m to the east of it.
    fn town() -> Vec<Part> {
        vec![cuboid("Tower", [10.0, 20.0, 30.0], [0.0, 0.0, 15.0]), cuboid("Hall", [16.0, 12.0, 5.0], [33.0, 0.0, 2.5])]
    }

    fn near(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    #[test]
    fn the_wind_from_each_bearing_blows_along_x_on_the_turned_case() {
        // y to the north: the hall, east of the tower, is upwind of it when the wind comes from the east
        let plan = WindPlan::new(&windy(town(), 200.0), &WindComfort { directions: 4, ..Default::default() }).unwrap();
        assert_eq!((plan.y_axis, plan.speed, plan.ground, &plan.heights[..]), (0.0, 8.0, 0.0, &[1.5, 1.75][..]));
        assert_eq!(plan.bearings, [0.0, 90.0, 180.0, 270.0]);
        let hall = |c: &Case| {
            let s = c.tunnel.parts[1].surface(std::path::Path::new(".")).unwrap();
            let (lo, hi) = s.aabb();
            [0, 1].map(|a| (0.5 * (lo[a] + hi[a])).round())
        };
        assert_eq!(plan.bearings.iter().map(|b| hall(&plan.case(*b))).collect::<Vec<_>>(), [[0.0, 33.0], [-33.0, 0.0], [0.0, -33.0], [33.0, 0.0]]);
        assert!(plan.case(90.0).wind_comfort.is_none());
        // the points go with it: the one in the middle of the hall stays there
        let i = plan.map.nearest(33.0, 0.0).unwrap();
        for b in &plan.bearings {
            let (p, h) = (plan.points(*b), hall(&plan.case(*b)));
            for (k, z) in [(0, 1.5), (1, 1.75)] {
                let p = p[k * plan.map.len() + i];
                assert!(near(p[0], h[0], 1e-9) && near(p[1], h[1], 1e-9) && p[2] == z, "{b}: {p:?} and {h:?}");
            }
        }
        // turned as a whole, 30° clockwise on the map
        let y30 = WindPlan::new(&windy(town(), 200.0), &WindComfort { directions: 12, y_axis: Some(30.0), ..Default::default() }).unwrap();
        assert_eq!(hall(&y30.case(300.0)), [33.0, 0.0]);
        // a town that stands turned for the wind from 300° is told so by its parts, and by its inlet
        let mut turned = windy(town(), 200.0);
        turned.turn_to_wind_from(300.0, &|_| Ok([0.0; 3])).unwrap();
        let told = WindPlan::new(&turned, &WindComfort { directions: 12, ..Default::default() }).unwrap();
        assert_eq!((told.y_axis, turned.wind_from()), (30.0, Some(300.0)));
        assert_eq!(told.case(300.0).tunnel.parts, turned.tunnel.parts, "as it stands");
        assert_eq!(plan.bearings.iter().map(|b| hall(&told.case(*b))).collect::<Vec<_>>(), plan.bearings.iter().map(|b| hall(&plan.case(*b))).collect::<Vec<_>>());
        // the south of the model comes to the inlet with the wind from there
        assert_eq!((turn(300.0, 30.0), turn(120.0, 30.0), turn(210.0, 30.0), turn(30.0, 30.0)), (0.0, 180.0, -90.0, 90.0));
    }

    #[test]
    fn buildings_from_a_map_say_where_north_is() {
        // two blocks from a map, imported with the wind from the south-west and from the west: the same town
        let dir = std::env::temp_dir().join(format!("fluidcraft-wind-comfort-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("blocks.geojson");
        let block = |x: f64, y: f64, w: f64, d: f64, h: f64| {
            let p = |x: f64, y: f64| format!("[{},{}]", 10.0 + x / 55_800.0, 60.0 + y / 111_400.0);
            let ring = [p(x, y), p(x + w, y), p(x + w, y + d), p(x, y + d), p(x, y)].join(",");
            format!(r#"{{"type":"Feature","properties":{{"building":"yes","height":{h}}},"geometry":{{"type":"Polygon","coordinates":[[{ring}]]}}}}"#)
        };
        std::fs::write(&file, format!(r#"{{"type":"FeatureCollection","features":[{},{}]}}"#, block(0.0, 0.0, 30.0, 12.0, 20.0), block(50.0, 25.0, 10.0, 40.0, 9.0))).unwrap();
        let part = |wind_from: Option<f64>, turned: f64| {
            let source = PartSource::Buildings { file: file.clone(), crop: None, wind_from, default_height: 10.0, level_height: 3.0 };
            let placement = Placement { rotate: [0.0, 0.0, turned], ..Placement::default() };
            Part { name: "Buildings".into(), source, placement, surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() }
        };
        let of = |wind_from, turned| WindPlan::new(&windy(vec![part(wind_from, turned)], 300.0), &WindComfort { directions: 8, ..Default::default() }).unwrap();
        let west = of(Some(270.0), 0.0);
        assert_eq!((west.y_axis, of(None, 0.0).y_axis, of(Some(225.0), 0.0).y_axis, of(Some(225.0), 45.0).y_axis), (0.0, 0.0, 315.0, 0.0));
        let corners = |p: &WindPlan, b: f64| p.case(b).tunnel.parts[0].surface(std::path::Path::new(".")).unwrap().tris;
        for other in [of(Some(225.0), 0.0), of(None, 0.0), of(Some(225.0), 100.0)] {
            for b in &west.bearings {
                let (a, o) = (corners(&west, *b), corners(&other, *b));
                assert_eq!(a.len(), o.len());
                let apart = a.iter().flatten().zip(o.iter().flatten()).flat_map(|(p, q)| [0, 1, 2].map(|k| (p[k] - q[k]).abs())).fold(0.0, f64::max);
                assert!(apart < 1e-6, "from {b}: {apart} m apart");
            }
        }
        // turned as much in a frame that looks down
        let mut c = windy(vec![part(Some(225.0), -45.0)], 300.0);
        c.setup.frames.0.push(Frame { name: "Site".into(), z: [0.0, 0.0, -1.0], ..Frame::lab() });
        c.tunnel.parts[0].placement.frame = Some("Site".into());
        let y_axis = WindPlan::new(&c, &WindComfort { directions: 8, ..Default::default() }).unwrap().y_axis;
        assert!(near(y_axis.min(360.0 - y_axis), 0.0, 1e-9), "{y_axis}");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_case_of_a_direction_shows_the_wind_where_people_walk_the_way_round_the_map_is() {
        for y_axis in [None, Some(30.0)] {
            let plan = WindPlan::new(&windy(town(), 200.0), &WindComfort { directions: 8, y_axis, ..Default::default() }).unwrap();
            let (m, first) = (&plan.map, plan.level(&plan.settings).unwrap() * plan.map.len());
            // the place in the middle of the map, and one ten rows further on
            let (from, to) = (m.point(0), m.point(m.len() - 1));
            let middle = m.nearest(0.5 * (from[0] + to[0]), 0.5 * (from[1] + to[1])).unwrap();
            for b in &plan.bearings {
                let SceneKind::Field(f) = plan.scene(*b).kind else { panic!("no field scene") };
                let (Drawn::Section { origin, normal }, View::Custom { eye, target, up }) = (&f.displayers[1].shape, f.view) else { panic!("{f:?}") };
                let places = plan.points(*b);
                let (at, on) = (places[first + middle], places[first + middle + 10 * m.count[0]]);
                assert!((*origin, *normal, eye[0], eye[1]) == (target, [0.0, 0.0, 1.0], target[0], target[1]) && target[2] == 1.75, "{b}: {f:?}");
                assert!((target[0] - at[0]).hypot(target[1] - at[1]) < m.spacing, "{b}: {target:?} and {at:?}");
                assert!((0..3).all(|k| near(on[k] - at[k], 10.0 * m.spacing * up[k], 1e-9)), "{b}: {up:?}, {at:?} to {on:?}");
                // seen 30° wide, all of the map is in the picture
                assert!((eye[2] - target[2]) * 15f64.to_radians().tan() > 0.5 * (to[0] - from[0]).max(to[1] - from[1]), "{b}: {eye:?}");
            }
        }
    }

    #[test]
    fn buildings_in_a_frame_are_on_the_map_where_the_frame_puts_them() {
        let mut c = windy(town(), 200.0);
        // x of the frame is y of the case
        c.setup.frames.0.push(Frame { name: "Site".into(), origin: [40.0, -25.0, 0.0], x: [0.0, 1.0, 0.0], ..Frame::lab() });
        c.tunnel.parts.iter_mut().for_each(|p| p.placement.frame = Some("Site".into()));
        let p = WindPlan::new(&c, &WindComfort { directions: 8, ..Default::default() }).unwrap();
        // the tower and the hall, from corner to corner: the frame says where they stand, and turns neither
        let blocks = [[35.0, -35.0, 45.0, -15.0], [32.0, 2.0, 48.0, 14.0]];
        for i in 0..p.map.len() {
            let [x, y] = p.map.point(i);
            let deep = blocks.map(|[x0, y0, x1, y1]: [f64; 4]| (x - x0).min(x1 - x).min(y - y0).min(y1 - y)).into_iter().fold(f64::MIN, f64::max);
            // (a point on a wall may be on either side)
            assert!(near(deep, 0.0, 1e-6) || p.inside[1][i] == (deep > 0.0), "{x}, {y}");
        }
        let mut lines = p.buildings(1);
        lines.sort_by(|a, b| area(b).total_cmp(&area(a)));
        assert_eq!(lines.len(), 2);
        for (line, [x0, y0, x1, y1]) in lines.iter().zip(blocks) {
            assert!(line.iter().all(|p| near(p[0].clamp(x0, x1), p[0], 1e-9) && near(p[1].clamp(y0, y1), p[1], 1e-9)) && near(area(line), (x1 - x0) * (y1 - y0), 1e-6), "{line:?}");
        }
    }

    #[test]
    fn the_map_reaches_as_far_as_the_tallest_building_is_high() {
        let plan = |settings: WindComfort| WindPlan::new(&windy(town(), 200.0), &settings);
        let p = plan(WindComfort { directions: 8, ..Default::default() }).unwrap();
        // x from −5 − 30 to 41 + 30 m, y from −10 − 30 to 10 + 30 m, a point every metre
        assert_eq!((p.map.first, p.map.spacing, p.map.count), ([-35.0, -40.0], 1.0, [107, 81]));
        assert_eq!((p.map.point(0), p.map.point(108), p.map.len()), ([-35.0, -40.0], [-34.0, -39.0], 107 * 81));
        // those in the tower and the hall
        let inside = |x: f64, y: f64| p.inside[1][p.map.nearest(x, y).unwrap()];
        assert!(inside(0.0, 0.0) && inside(4.0, -9.0) && inside(33.0, 5.0));
        assert!(!inside(6.0, 0.0) && !inside(15.0, 0.0) && !inside(33.0, 7.0));
        let within = |lo: f64, hi: f64| (hi.ceil() - lo.floor() - 1.0) as usize;
        let n = p.inside[1].iter().filter(|i| **i).count();
        assert_eq!(p.inside[0], p.inside[1], "the walls are upright");
        assert!((within(-5.0, 5.0) * within(-10.0, 10.0) + within(25.0, 41.0) * within(-6.0, 6.0)..=11 * 21 + 17 * 13).contains(&n), "{n}");
        assert_eq!(p.map.nearest(100.0, 0.0), None);
        // as you say it
        let p = plan(WindComfort { area: Some([-7.0, -4.0, 9.9, 6.0]), spacing: Some(2.0), standard: WindStandard::Lawson, ..Default::default() }).unwrap();
        assert_eq!((p.map.first, p.map.count), ([-6.0, -4.0], [8, 6]));
        assert_eq!((p.level(&p.settings), p.level(&WindComfort { height: Some(3.0), ..Default::default() }).is_err()), (Ok(0), true));
        assert_eq!(plan(WindComfort { height: Some(3.0), ..Default::default() }).unwrap().heights, [3.0]);
        let refused = |s: WindComfort| plan(s).unwrap_err();
        let e = refused(WindComfort { area: Some([-100.0, -100.0, 100.0, 100.0]), spacing: Some(0.5), ..Default::default() });
        assert!(e.contains("160801 points") && e.contains("put them 1 m apart"), "{e}");
        let e = refused(WindComfort { area: Some([0.0, 0.0, 1.0, 10.0]), spacing: Some(5.0), ..Default::default() });
        assert!(e.contains("no room for points"), "{e}");
        let e = refused(WindComfort { area: Some([-300.0, 0.0, 10.0, 10.0]), ..Default::default() });
        assert!(e.contains("outside the domain when the wind comes from") && e.contains("region.set"), "{e}");
        // with less room round the buildings, the map is smaller, for every direction
        let small = WindPlan::new(&windy(town(), 20.0), &WindComfort { directions: 12, ..Default::default() }).unwrap();
        assert!(small.map.first[0] > -35.0 && small.map.first[0] < -5.0, "{:?}", small.map);
    }

    /// The area a closed line holds on its left, m².
    fn area(line: &[[f64; 2]]) -> f64 {
        (0..line.len()).map(|i| (line[i], line[(i + 1) % line.len()])).map(|(a, b)| 0.5 * (a[0] * b[1] - a[1] * b[0])).sum()
    }

    #[test]
    fn buildings_are_cut_at_the_height_people_walk_at() {
        // a house, and a gate of two legs with a roof across them 3 m up
        let parts = vec![
            cuboid("House", [10.0, 6.0, 8.0], [0.0, 0.0, 4.0]),
            cuboid("Leg", [2.0, 4.0, 5.0], [20.0, 0.0, 2.5]),
            cuboid("Other leg", [2.0, 4.0, 5.0], [28.0, 0.0, 2.5]),
            cuboid("Roof", [6.0, 4.0, 2.0], [24.0, 0.0, 4.0]),
        ];
        let p = WindPlan::new(&windy(parts, 60.0), &WindComfort { directions: 4, ..Default::default() }).unwrap();
        let mut lines = p.buildings(1);
        lines.sort_by(|a, b| area(b).total_cmp(&area(a)));
        assert_eq!(lines.iter().map(|l| (l.len(), area(l).round())).collect::<Vec<_>>(), [(4, 60.0), (4, 8.0), (4, 8.0)]);
        assert!(lines[0].iter().all(|p| p[0].abs() == 5.0 && p[1].abs() == 3.0), "{lines:?}");
        // the roof is in the way higher up, and touches the legs there
        let high: f64 = cut(&p.surface, 4.0).iter().map(|l| area(l)).sum();
        assert!((high - 60.0 - 8.0 - 8.0 - 24.0).abs() < 1e-9, "{high}");
        // a yard in the house is a hole: the walls round it run the other way
        let mut yard = p.surface.clone();
        let walls = crate::parts::surface(&[cuboid("Yard", [4.0, 2.0, 8.0], [0.0, 0.0, 4.0])], std::path::Path::new(".")).unwrap().mesh();
        yard.extend(walls.tris.iter().map(|t| [t[0], t[2], t[1]]));
        let (outer, hole): (Vec<_>, Vec<_>) = cut(&yard, 1.75).into_iter().map(|l| area(&l)).partition(|a| *a > 0.0);
        assert!(outer.len() == 3 && hole.len() == 1 && (hole[0] + 8.0).abs() < 1e-9, "{outer:?} {hole:?}");
    }

    #[test]
    fn a_case_without_a_wind_or_a_ground_says_what_to_do() {
        let settings = WindComfort::default();
        let mut c = windy(town(), 200.0);
        c.setup.apply(SetupEdit::SetBoundaryWind { region: "Tunnel".into(), name: "Inlet".into(), wind: None }).unwrap();
        assert!(WindPlan::new(&c, &settings).unwrap_err().contains("boundary.wind"));
        // a floor that follows the size of the turned buildings is no ground
        let mut c = windy(town(), 200.0);
        c.setup.apply(SetupEdit::SetRegion { name: "Tunnel".into(), physics: None, domain: Some(Domain::part_lengths([3.0, 3.0, 3.0, 3.0, 1.0, 3.0])) }).unwrap();
        assert!(WindPlan::new(&c, &settings).unwrap_err().contains("z_min 0"));
        // unless the wind says where the ground is
        let known = WindProfile { ground: Some(-2.0), ..LAND };
        c.setup.apply(SetupEdit::SetBoundaryWind { region: "Tunnel".into(), name: "Inlet".into(), wind: Some(known) }).unwrap();
        assert_eq!(WindPlan::new(&c, &settings).unwrap().points(0.0)[0][2], -0.5);
        assert!(WindPlan::new(&windy(town(), 200.0), &WindComfort { directions: 2, ..settings }).unwrap_err().contains("4 to 36"));
    }

    #[test]
    fn open_land_has_the_wind_of_the_climate() {
        let climate = WindClimate {
            place: "Test".into(),
            height: 10.0,
            roughness_length: 0.03,
            calm: 0.0,
            sectors: (0..12).map(|i| WindSector { from: 30.0 * i as f64, percent: 100.0 / 12.0 + 0.5 * (i as f64 - 5.5), scale: 4.0 + 0.2 * i as f64, shape: 2.0 }).collect(),
        };
        let settings = WindComfort { climate: Some(climate.clone()), ..Default::default() };
        let plan = WindPlan::new(&windy(town(), 200.0), &settings).unwrap();
        // the wind measured where nothing disturbs it, but for a point the mesh has in the tower's wall
        let n = plan.map.len();
        let mut speeds: Vec<f32> = [1.5, 1.75].iter().flat_map(|z| vec![LAND.speed(8.0, *z) as f32; n]).collect();
        let wall = plan.map.nearest(6.0, 0.0).unwrap();
        speeds[wall] = f32::NAN;
        speeds[n + wall] = f32::NAN;
        let shares = plan.shares(&speeds);
        let tower = plan.map.nearest(0.0, 0.0).unwrap();
        assert_eq!((shares.len(), shares[1][tower]), (2, None));
        assert!(shares[1][wall].is_some_and(|s| (s * 8.0 - speeds[n]).abs() < 1e-5));
        // each standard at its own height, from the same measurement
        for (standard, z) in [(WindStandard::Nen8100, 1.75), (WindStandard::Lawson, 1.5), (WindStandard::LawsonLddc, 1.5)] {
            let settings = WindComfort { standard, ..settings.clone() };
            let judged = plan.judge(&settings, &vec![&shares[..]; 12]).unwrap();
            assert_eq!(judged[tower], None);
            let want = climate.judge(standard, |_| climate.at_site(&LAND) * LAND.speed(1.0, z));
            assert!(near(plan.open_land(&settings).unwrap().mean, want.mean, 1e-12));
            for i in [0, wall, n - 1] {
                let p = judged[i].unwrap();
                assert!(p.class == want.class && near(p.percent, want.percent, 1e-4) && near(p.mean, want.mean, 1e-5) && near(p.strong, want.strong, 1e-5), "{p:?} and {want:?}");
            }
        }
        // gusts, where they count: none on a lattice without them, those of the wind with them, and with finite volumes what
        // the turbulence model has of them
        let london = WindComfort { standard: WindStandard::LawsonLddc, ..settings.clone() };
        let gusty = WindProfile { gusts: Some(Default::default()), ..LAND };
        let ours = [WindPlan { wind: LAND, ..plan.clone() }, WindPlan { wind: gusty, ..plan.clone() }, WindPlan { modelled: true, ..plan.clone() }];
        let (mean, friction) = (LAND.speed(1.0, 1.5), LAND.friction_velocity(1.0));
        for (p, swings) in ours.iter().zip([0.0, (2.4 * friction).min(0.6 * mean), (2.0f64 / 3.0 / 0.3).sqrt() * friction]) {
            let there = mean.max((mean + 3.5 * swings) / 1.85);
            let want = climate.judge(WindStandard::LawsonLddc, |_| climate.at_site(&LAND) * there);
            let open = p.open_land(&london).unwrap();
            assert!(near(open.percent, want.percent, 1e-9) && near(open.strong, want.strong, 1e-9) && near(open.mean, climate.at_site(&LAND) * mean * climate.mean(), 1e-9), "{open:?} and {want:?}");
            let by_mean = p.open_land(&WindComfort { gusts: Some(false), ..london.clone() }).unwrap();
            assert!(if swings > 0.0 { open.strong > 1.1 * by_mean.strong } else { open == by_mean }, "{open:?} and {by_mean:?}");
        }
        // where one direction is not known there is no answer
        let unknown = plan.shares(&vec![f32::NAN; 2 * n]);
        let mut some = vec![&shares[..]; 12];
        some[4] = &unknown;
        assert!(plan.judge(&settings, &some).unwrap().iter().all(Option::is_none));
        assert!(plan.judge(&WindComfort { climate: None, ..settings }, &some).unwrap_err().contains("wind_comfort.climate"));
    }
}
