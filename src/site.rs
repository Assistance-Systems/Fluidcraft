// SPDX-License-Identifier: AGPL-3.0-or-later
//! Where the wind of a case comes from. A wind tunnel's flow runs along +X whatever the bearing of
//! the wind, so a wind from elsewhere is the same tunnel with everything on its floor turned, as on
//! a wind tunnel's turntable. Each part is drawn with north along +Y; how far it is turned about the
//! vertical axis tells where the wind comes from ([`Case::wind_from`]), so a part turned by hand
//! tells it too. [`Case::turn_to_wind_from`] turns the whole site: the parts, the points at a place
//! on them and the trees around them. What looks along the wind stays with the wind: the directions
//! of the forces, section planes and views.

use crate::buildings::turn_into_wind;
use crate::case::{Case, MeshKind, PolySource, ReportKind};
use crate::geometry::{add, sub, V3};
use crate::model::{inlet_velocity, main_inlet};
use crate::parts::{Part, PartSource, Pivot};
use fluidcraft_case::scene::PartShape;
use fluidcraft_case::setup::{turned_by, ZoneShape};
use fluidcraft_case::zones::{PhysicsZone, ZoneModel};
use serde_json::Value;

/// Without the last digits a turn leaves: nanometres, and billionths of a degree. What lands that near a
/// whole tenth of a millimetre was there before the turn: a shed at 30 m that has gone round with the
/// wind is at 30 m again, not at 29.999999999 m, however many turns it took.
pub(crate) fn tidy(x: f64) -> f64 {
    let round = |to: f64| (x * to).round() / to + 0.0;
    let near = round(1e4);
    if (x - near).abs() < 1e-7 {
        near
    } else {
        round(1e9)
    }
}

/// The bearing of the wind that runs along +X past a drawing turned by `turn` degrees about the
/// vertical axis, degrees clockwise from north from 0 up to 360: [`turn_into_wind`] the other way.
fn wind_past(turn: f64) -> f64 {
    tidy(turn + 270.0).rem_euclid(360.0)
}

/// A turn about a vertical axis through `about` (its x and y are used), counter-clockwise seen from
/// above. What it turns stays in the case, for people to read and edit, so its numbers are tidied. A
/// copy that only runs is turned by [`crate::turntable::Turntable`].
struct Turn {
    about: V3,
    degrees: f64,
}

impl Turn {
    fn vector(&self, v: V3) -> V3 {
        turned_by(v, self.degrees).map(tidy)
    }

    fn point(&self, p: V3) -> V3 {
        let to = self.vector(sub(p, self.about));
        [tidy(self.about[0] + to[0]), tidy(self.about[1] + to[1]), p[2]]
    }

    /// A box of `size` about `centre` that stands `turn` degrees round before. One whose sides come to
    /// lie along x and y is a plain box (again).
    fn cuboid(&self, centre: V3, size: V3, turn: f64) -> ZoneShape {
        // (half way round it fills the same room)
        let (centre, turn) = (self.point(centre), tidy(turn + self.degrees).rem_euclid(180.0));
        let sides = match turn {
            0.0 => size,
            90.0 => [size[1], size[0], size[2]],
            _ => return ZoneShape::TurnedBox { centre, size, turn },
        };
        let half = sides.map(|s| 0.5 * s);
        ZoneShape::Box { min: sub(centre, half).map(tidy), max: add(centre, half).map(tidy) }
    }

    fn shape(&self, shape: &mut ZoneShape) {
        match shape {
            ZoneShape::Sphere { centre, .. } => *centre = self.point(*centre),
            ZoneShape::Cylinder { centre, axis, .. } => (*centre, *axis) = (self.point(*centre), self.vector(*axis)),
            ZoneShape::Box { min, max } => *shape = self.cuboid(add(*min, *max).map(|x| 0.5 * x), sub(*max, *min), 0.0),
            ZoneShape::TurnedBox { centre, size, turn } => *shape = self.cuboid(*centre, *size, *turn),
        }
    }

    /// A zone with the directions its model has of its own.
    fn zone(&self, z: &mut PhysicsZone) {
        self.shape(&mut z.shape);
        match &mut z.model {
            ZoneModel::Porous(p) => (p.direction_1, p.direction_2) = (self.vector(p.direction_1), self.vector(p.direction_2)),
            ZoneModel::Rotating(r) => (r.origin, r.axis) = (r.origin.map(|o| self.point(o)), r.axis.map(|a| self.vector(a))),
            // these follow the shape's axis, or have no direction
            ZoneModel::ActuatorDisk(_) | ZoneModel::Net(_) | ZoneModel::Fan(_) | ZoneModel::ActuatorLine(_) | ZoneModel::Vegetation(_) => {}
        }
    }

    fn derived_part(&self, shape: &mut PartShape) {
        let cuboid = |centre, size, turn| match self.cuboid(centre, size, turn) {
            ZoneShape::TurnedBox { centre, size, turn } => PartShape::TurnedBox { centre, size, turn },
            plain => {
                let (min, max) = plain.bounds();
                PartShape::Cuboid { min, max }
            }
        };
        match shape {
            PartShape::Point { at } => *at = self.point(*at),
            PartShape::Line { from, to, .. } | PartShape::Cylinder { from, to, .. } => (*from, *to) = (self.point(*from), self.point(*to)),
            PartShape::Sphere { centre, .. } => *centre = self.point(*centre),
            PartShape::Cuboid { min, max } => *shape = cuboid(add(*min, *max).map(|x| 0.5 * x), sub(*max, *min), 0.0),
            PartShape::TurnedBox { centre, size, turn } => *shape = cuboid(*centre, *size, *turn),
            PartShape::Grid { origin, u, v, .. } => (*origin, *u, *v) = (self.point(*origin), self.vector(*u), self.vector(*v)),
            // cuts through the whole flow stay with the wind
            PartShape::Plane { .. } | PartShape::Isosurface { .. } | PartShape::Threshold { .. } | PartShape::Stl { .. } => {}
        }
    }
}

/// Whether [`Turn::derived_part`] turns a derived part of this shape: it is at a place on the site.
fn turns(shape: &PartShape) -> bool {
    !matches!(shape, PartShape::Plane { .. } | PartShape::Isosurface { .. } | PartShape::Threshold { .. } | PartShape::Stl { .. })
}

/// The first object in `v`, a part of the setup, that has a point of its own in the case: its name.
fn placed<'a>(v: &'a Value, mut name: &'a str) -> Option<&'a str> {
    const POINTS: [&str; 9] = ["at", "from", "to", "centre", "origin", "position", "point", "min", "max"];
    match v {
        Value::Object(o) => {
            name = o.get("name").and_then(Value::as_str).unwrap_or(name);
            let point = |(k, x): (&String, &Value)| POINTS.contains(&k.as_str()) && x.as_array().is_some_and(|a| a.len() == 3 && a.iter().all(Value::is_number));
            if o.iter().any(point) {
                return Some(name);
            }
            o.values().find_map(|x| placed(x, name))
        }
        Value::Array(a) => a.iter().find_map(|x| placed(x, name)),
        _ => None,
    }
}

/// How far the site of `case` has been turned from how it is drawn, with north along +Y, as its parts
/// tell: degrees counter-clockwise from 0 up to 360, which is also the bearing that the case's +Y points
/// to. A map knows where its north is; without one the parts must agree. None when they do not, or when
/// one stands in a frame.
pub fn turned(case: &Case) -> Option<f64> {
    let of = |p: &Part| {
        let drawn = match p.source {
            PartSource::Buildings { wind_from: Some(b), .. } => turn_into_wind(b),
            _ => 0.0,
        };
        p.placement.frame.is_none().then(|| tidy(drawn + p.placement.rotate[2]).rem_euclid(360.0))
    };
    let parts = &case.tunnel.parts;
    if let Some(map) = parts.iter().find(|p| matches!(p.source, PartSource::Buildings { .. })) {
        return of(map);
    }
    let mut all = parts.iter().map(of);
    // (one file, not placed by the case yet, is as it was drawn)
    let Some(first) = all.next() else { return Some(0.0) };
    first.filter(|t| all.all(|other| other == Some(*t)))
}

impl Case {
    /// Where the wind comes from, degrees clockwise from north from 0 up to 360, in a wind tunnel
    /// with a wind profile at its inlet, as the parts stand ([`turned`]; a study of the wind comfort can
    /// say otherwise). None in another case, for a wind that does not run along +X, and when it is not
    /// known where north is.
    pub fn wind_from(&self) -> Option<f64> {
        let inlet = self.setup.regions.get(0).and_then(main_inlet).filter(|b| b.wind.is_some() && b.direction_frame.is_none())?;
        let along_x = inlet_velocity(inlet).is_some_and(|(_, d)| d[0] > 1.0 - 1e-9);
        if !along_x || !self.is_tunnel_region() {
            return None;
        }
        self.wind_comfort.as_ref().and_then(|w| w.y_axis).or_else(|| turned(self)).map(wind_past)
    }

    /// Why the wind cannot be made to come from elsewhere, in words, as far as it does not depend on
    /// where from.
    pub fn wind_stays(&self) -> Option<String> {
        if self.wind_from().is_none() {
            return Some(match self.setup.regions.get(0).and_then(main_inlet).is_some_and(|b| b.wind.is_some()) {
                true => "the wind's bearing is not known: it is told by how the parts are turned about Z, and they are not turned alike (or the wind does not run along +X)".into(),
                false => "the case has no wind with a bearing: give its inlet a wind profile first (boundary.wind)".into(),
            });
        }
        let stays = |what: &str, name: &str| Some(format!("{what} \"{name}\" has a place of its own in the case and cannot be turned with the parts"));
        if self.wind_comfort.is_some() {
            return Some("the study of the wind comfort round the buildings runs the wind from every direction by itself (Tools > Wind comfort)".into());
        }
        if let Some(p) = self.tunnel.parts.iter().find(|p| p.placement.frame.is_some()) {
            return Some(format!("part \"{}\" stands in a coordinate frame, which cannot be turned with the other parts", p.name));
        }
        if let Some(b) = self.setup.bodies.get(0) {
            return stays("body", &b.name);
        }
        if let Some(p) = self.derived_parts.iter().find(|p| matches!(p.shape, PartShape::Stl { .. })) {
            return stays("derived part", &p.name);
        }
        // (the zones turn with the site)
        let mut setup = serde_json::to_value((&self.setup.regions, &self.setup.physics)).unwrap_or_default();
        for r in setup[0].as_array_mut().into_iter().flatten() {
            r["zones"] = Value::Null;
        }
        placed(&setup, "the case").and_then(|name| stays("something in", name))
    }

    /// Let the wind come from `bearing`, degrees clockwise from north: turn the parts about the
    /// vertical axis through the first of them (through a map's own origin, when one is a map), and
    /// with them the points, lines and trees that are at a place on the site. `centre` gives the
    /// centre of a part's box as its source makes it, m, before it is placed. An error leaves the
    /// case as it was.
    pub fn turn_to_wind_from(&mut self, bearing: f64, centre: &dyn Fn(&Part) -> Result<V3, String>) -> Result<(), String> {
        if let Some(why) = self.wind_stays() {
            return Err(why);
        }
        let was = self.wind_from().unwrap_or_default();
        let degrees = tidy(turn_into_wind(bearing) - turn_into_wind(was));
        if self.tunnel.parts.is_empty() || degrees == 0.0 {
            return Ok(());
        }
        let map = |p: &Part| matches!(p.source, PartSource::Buildings { .. });
        let pivot = |p: &Part| match p.placement.pivot {
            Pivot::Centre if !map(p) => Ok(add(centre(p)?, p.placement.translate)),
            _ => Ok(p.placement.translate),
        };
        let stand: Vec<V3> = self.tunnel.parts.iter().map(pivot).collect::<Result<_, String>>()?;
        let turn = Turn { about: stand[self.tunnel.parts.iter().position(map).unwrap_or(0)], degrees };
        for (p, at) in self.tunnel.parts.iter_mut().zip(stand) {
            let to = turn.point(at);
            for a in 0..2 {
                p.placement.translate[a] = tidy(p.placement.translate[a] + to[a] - at[a]);
            }
            match &mut p.source {
                PartSource::Buildings { wind_from, .. } => *wind_from = Some(wind_past(turn_into_wind(wind_from.unwrap_or(270.0)) + degrees)),
                _ => p.placement.rotate[2] = tidy(turn_into_wind(wind_past(p.placement.rotate[2] + degrees))),
            }
        }
        for r in &mut self.reports.0 {
            match &mut r.kind {
                ReportKind::Moment { about, .. } | ReportKind::MomentCoefficient { about, .. } => *about = turn.point(*about),
                ReportKind::Probe { at, at_part: None, .. } => *at = turn.point(*at),
                _ => {}
            }
        }
        self.derived_parts.0.iter_mut().for_each(|p| turn.derived_part(&mut p.shape));
        self.setup.regions.0.iter_mut().flat_map(|r| &mut r.zones.0).for_each(|z| turn.zone(z));
        for m in &mut self.meshes.0 {
            if let MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } = &mut m.kind {
                zones.iter_mut().for_each(|z| turn.shape(&mut z.shape));
            }
        }
        Ok(())
    }

    /// Take over from `other`, a case of the same site, how everything on the site stands: all that
    /// [`Case::turn_to_wind_from`] changes.
    pub fn stand_as_in(&mut self, other: &Case) {
        if self.tunnel.parts.is_empty() {
            // (its one file, placed by the other)
            self.tunnel.parts = other.tunnel.parts.clone();
        }
        let several = self.tunnel.parts.len() > 1;
        for p in &mut self.tunnel.parts {
            let Some(q) = other.tunnel.parts.iter().find(|q| q.name == p.name) else { continue };
            p.placement.rotate[2] = q.placement.rotate[2];
            if several {
                (p.placement.translate[0], p.placement.translate[1]) = (q.placement.translate[0], q.placement.translate[1]);
            }
            if let (PartSource::Buildings { wind_from, .. }, PartSource::Buildings { wind_from: b, .. }) = (&mut p.source, &q.source) {
                *wind_from = *b;
            }
        }
        for r in &mut self.reports.0 {
            match (&mut r.kind, other.reports.by_name(&r.name).map(|o| &o.kind)) {
                (ReportKind::Moment { about, .. }, Some(ReportKind::Moment { about: b, .. }))
                | (ReportKind::MomentCoefficient { about, .. }, Some(ReportKind::MomentCoefficient { about: b, .. })) => *about = *b,
                (ReportKind::Probe { at, .. }, Some(ReportKind::Probe { at: b, .. })) => *at = *b,
                _ => {}
            }
        }
        for p in self.derived_parts.0.iter_mut().filter(|p| turns(&p.shape)) {
            if let Some(q) = other.derived_parts.by_name(&p.name).filter(|q| turns(&q.shape)) {
                p.shape = q.shape.clone();
            }
        }
        for r in &mut self.setup.regions.0 {
            let Some(o) = other.setup.regions.by_name(&r.name) else { continue };
            for z in &mut r.zones.0 {
                let Some(there) = o.zones.by_name(&z.name) else { continue };
                z.shape = there.shape.clone();
                match (&mut z.model, &there.model) {
                    (ZoneModel::Porous(p), ZoneModel::Porous(q)) => (p.direction_1, p.direction_2) = (q.direction_1, q.direction_2),
                    (ZoneModel::Rotating(r), ZoneModel::Rotating(q)) => (r.origin, r.axis) = (q.origin, q.axis),
                    _ => {}
                }
            }
        }
        for m in &mut self.meshes.0 {
            let of = |m: &crate::case::MeshSpec| match &m.kind {
                MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } => zones.clone(),
                _ => vec![],
            };
            let theirs = other.meshes.by_name(&m.name).map(of).unwrap_or_default();
            if let MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } = &mut m.kind {
                zones.iter_mut().for_each(|z| z.shape = theirs.iter().find(|t| t.name == z.name).unwrap_or(z).shape.clone());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::case::Report;
    use crate::model::{TemplateInputs, WindTunnel};
    use crate::parts::Placement;
    use fluidcraft_case::objects::ObjectList;
    use fluidcraft_case::scene::DerivedPart;
    use fluidcraft_case::wind::WindProfile;

    /// A house of 12 × 8 × 6 m at 20 m, 10 m and a shed of 4 × 4 × 3 m a little east of it, in a
    /// west wind.
    fn site() -> Case {
        let mut c = Case::from_template(&TemplateInputs::WindTunnel(WindTunnel::default()));
        c.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Inlet").unwrap().wind = Some(WindProfile::default());
        let part = |name: &str, size: V3, translate: V3| Part {
            name: name.into(),
            source: PartSource::Box { size },
            placement: Placement { translate, ..Placement::centred() },
            surface_ops: vec![],
            feature_angle: crate::parts::auto_feature_angle(),
        };
        c.tunnel.parts = vec![part("House", [12.0, 8.0, 6.0], [20.0, 10.0, 3.0]), part("Shed", [4.0, 4.0, 3.0], [30.0, 10.0, 1.5])];
        c.reports.add(Report::new("Tips over", ReportKind::Moment { axis: [0.0, 1.0, 0.0], about: [20.0, 10.0, 0.0] }));
        c.reports.add(Report::new("At the door", ReportKind::Probe { at: [20.0, 5.0, 1.5], quantity: Default::default(), field: None, at_part: None, field_unit: String::new() }));
        c.derived_parts = ObjectList(vec![DerivedPart { name: "Path".into(), shape: PartShape::Line { from: [26.0, 10.0, 1.5], to: [28.0, 10.0, 1.5], points: 0 }, group: None }]);
        c
    }

    fn centre(_: &Part) -> Result<V3, String> {
        Ok([0.0; 3])
    }

    fn point(c: &Case, name: &str) -> V3 {
        match c.reports.by_name(name).unwrap().kind {
            ReportKind::Moment { about, .. } => about,
            ReportKind::Probe { at, .. } => at,
            _ => unreachable!(),
        }
    }

    /// How the parts are turned tells where the wind comes from, and a turned site has everything on
    /// it where it was, seen from the house.
    #[test]
    fn a_wind_from_elsewhere_turns_the_whole_site() {
        let mut c = site();
        let first = c.clone();
        assert_eq!(c.wind_from(), Some(270.0), "as drawn, the wind along +X is a west wind");
        // a wind from the south: east, where the shed is, is now to the right of the wind
        c.turn_to_wind_from(180.0, &centre).unwrap();
        assert_eq!(c.wind_from(), Some(180.0));
        let [house, shed] = [0, 1].map(|i| c.tunnel.parts[i].placement.clone());
        assert_eq!((house.translate, house.rotate), ([20.0, 10.0, 3.0], [0.0, 0.0, -90.0]), "the house turns where it is");
        assert_eq!((shed.translate, shed.rotate), ([20.0, 0.0, 1.5], [0.0, 0.0, -90.0]));
        assert_eq!(point(&c, "Tips over"), [20.0, 10.0, 0.0]);
        assert_eq!(point(&c, "At the door"), [15.0, 10.0, 1.5], "the door in the south wall meets the wind");
        assert!(matches!(c.derived_parts.0[0].shape, PartShape::Line { from: [20.0, 4.0, 1.5], to: [20.0, 2.0, 1.5], .. }), "{:?}", c.derived_parts.0[0].shape);
        // any way round, and back
        for from in [33.0, 225.0, 359.5, 0.0, 90.0, 270.0] {
            c.turn_to_wind_from(from, &centre).unwrap();
            assert_eq!(c.wind_from(), Some(from));
        }
        assert_eq!((&c.tunnel.parts, &c.reports, &c.derived_parts), (&first.tunnel.parts, &first.reports, &first.derived_parts));
        // a bearing past north, either way
        c.turn_to_wind_from(-45.0, &centre).unwrap();
        assert_eq!(c.wind_from(), Some(315.0));
        c.turn_to_wind_from(360.0, &centre).unwrap();
        assert_eq!(c.wind_from(), Some(0.0));

        // the same turn taken over from the case that has it
        let mut told = first.clone();
        told.stand_as_in(&c);
        assert_eq!((&told.tunnel.parts, &told.reports, &told.derived_parts), (&c.tunnel.parts, &c.reports, &c.derived_parts));
    }

    /// Trees, screens and the mesh's zones turn with the site, whatever the angle, and stand as plain
    /// boxes again where they can.
    #[test]
    fn zones_turn_with_the_site() {
        use fluidcraft_case::setup::MeshZone;
        use fluidcraft_case::zones::{Porous, Rotating};
        let mut c = site();
        let cuboid = |min: V3, max: V3| ZoneShape::Box { min, max };
        let zone = |name: &str, shape: ZoneShape, model: ZoneModel| PhysicsZone { name: name.into(), shape, model, refine: Default::default(), provenance: Default::default() };
        let screen = Porous { viscous: [0.0; 3], inertial: [4.0, 0.0, 0.0], direction_1: [1.0, 0.0, 0.0], direction_2: [0.0, 1.0, 0.0], porosity: 1.0, fit: None };
        let fan: Rotating = serde_json::from_value(serde_json::json!({"rpm": 100.0, "origin": [20.0, 16.0, 4.0], "axis": [0.0, 1.0, 0.0]})).unwrap();
        for z in [
            zone("Hedge", cuboid([4.0, 0.0, 0.0], [6.0, 20.0, 2.0]), ZoneModel::Vegetation(Default::default())),
            zone("Screen", cuboid([34.0, 8.0, 0.0], [34.2, 12.0, 3.0]), ZoneModel::Porous(screen)),
            zone("Fan", ZoneShape::Cylinder { centre: [20.0, 16.0, 4.0], axis: [0.0, 1.0, 0.0], radius: 1.0, length: 0.5 }, ZoneModel::Rotating(fan)),
        ] {
            c.setup.regions.0[0].zones.add(z);
        }
        for m in &mut c.meshes.0 {
            if let MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } = &mut m.kind {
                *zones = vec![MeshZone { name: "Yard".into(), shape: cuboid([24.0, 8.0, 0.0], [28.0, 12.0, 2.0]), size: 0.2 }];
            }
        }
        c.derived_parts.0.push(DerivedPart::new("Yard", PartShape::Cuboid { min: [24.0, 8.0, 0.0], max: [28.0, 12.0, 2.0] }));
        let yard = |c: &Case| {
            let zones = c.meshes.iter().find_map(|m| match &m.kind {
                MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } => Some(zones.clone()),
                _ => None,
            });
            zones.unwrap()[0].shape.clone()
        };
        let first = c.clone();

        // a north wind: what was west of the house is to the right of it
        c.turn_to_wind_from(0.0, &centre).unwrap();
        let shape = |c: &Case, i: usize| c.setup.regions.0[0].zones.0[i].shape.clone();
        assert_eq!(shape(&c, 0), cuboid([10.0, -6.0, 0.0], [30.0, -4.0, 2.0]));
        let ZoneModel::Porous(p) = &c.setup.regions.0[0].zones.0[1].model else { unreachable!() };
        assert_eq!((p.direction_1, p.direction_2), ([0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]), "the screen resists the wind through it, wherever that comes from");

        // from the south-west
        c.turn_to_wind_from(225.0, &centre).unwrap();
        let side = 0.5f64.sqrt();
        let near = |a: V3, b: V3| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-8);
        let ZoneShape::TurnedBox { centre: at, size, turn } = shape(&c, 0) else { panic!("{:?}", shape(&c, 0)) };
        assert!(near(at, [20.0 - 15.0 * side, 10.0 + 15.0 * side, 1.0]) && (size, turn) == ([20.0, 2.0, 2.0], 45.0), "{at:?} {size:?} {turn}");
        let ZoneModel::Rotating(r) = &c.setup.regions.0[0].zones.0[2].model else { unreachable!() };
        assert!(near(r.origin.unwrap(), [20.0 + 6.0 * side, 10.0 + 6.0 * side, 4.0]) && near(r.axis.unwrap(), [side, side, 0.0]), "{r:?}");
        let ZoneShape::TurnedBox { centre: at, size, turn } = yard(&c) else { panic!("{:?}", yard(&c)) };
        assert!(near(at, [20.0 + 6.0 * side, 10.0 - 6.0 * side, 1.0]) && (size, turn) == ([4.0, 4.0, 2.0], 45.0), "{at:?} {size:?} {turn}");
        assert_eq!(c.derived_parts.0[1].shape, PartShape::TurnedBox { centre: at, size, turn });

        // the same taken over from the case that has it
        let mut told = first.clone();
        told.stand_as_in(&c);
        assert_eq!((&told.setup.regions.0[0].zones, &told.meshes, &told.derived_parts), (&c.setup.regions.0[0].zones, &c.meshes, &c.derived_parts));

        // and home again, as it was given
        c.turn_to_wind_from(270.0, &centre).unwrap();
        assert_eq!((&c.setup.regions.0[0].zones, &c.meshes, &c.derived_parts), (&first.setup.regions.0[0].zones, &first.meshes, &first.derived_parts));
    }

    /// Without a wind, with parts that stand askew of each other, and with something that would stay
    /// behind, the wind keeps its bearing, and says why.
    #[test]
    fn a_wind_that_cannot_turn_says_why() {
        let mut c = site();
        c.tunnel.parts[1].placement.rotate[2] = 10.0;
        assert_eq!(c.wind_from(), None);
        assert!(c.turn_to_wind_from(0.0, &centre).unwrap_err().contains("not turned alike"));
        let mut c = site();
        c.setup.regions.0[0].boundaries.0.iter_mut().for_each(|b| b.wind = None);
        assert_eq!(c.wind_from(), None);
        assert!(c.wind_stays().unwrap().contains("no wind with a bearing"));
        assert_eq!(site().wind_stays(), None);
        // a part that hangs in a frame, and a case whose study tries every wind by itself
        let mut c = site();
        c.tunnel.parts[1].placement.frame = Some("Crane".into());
        c.wind_comfort = Some(fluidcraft_case::wind_comfort::WindComfort { y_axis: Some(0.0), ..Default::default() });
        assert!(c.wind_stays().unwrap().contains("Tools > Wind comfort"));
        assert_eq!(c.wind_from(), Some(270.0), "as its study says");
        c.wind_comfort = Some(Default::default());
        assert_eq!(c.wind_from(), None, "north is not known");
        // a smoke source has a place of its own
        let v =
            serde_json::json!([[{"name": "Tunnel", "zones": null, "sources": [{"name": "Chimney", "shape": {"type": "sphere", "centre": [1.0, 2.0, 3.0], "radius": 0.5}}]}], []]);
        assert_eq!(placed(&v, "the case"), Some("Chimney"));
    }
}
