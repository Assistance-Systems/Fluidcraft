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
use fluidcraft_case::setup::ZoneShape;
use fluidcraft_case::zones::ZoneModel;
use serde_json::Value;

/// Without the last digits a turn leaves: nanometres, and billionths of a degree. What lands that near a
/// whole tenth of a millimetre was there before the turn: a shed at 30 m that has gone round with the
/// wind is at 30 m again, not at 29.999999999 m, however many turns it took.
fn tidy(x: f64) -> f64 {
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
/// above.
struct Turn {
    about: V3,
    sin: f64,
    cos: f64,
    /// A quarter turn or several, which keep a box along the axes one.
    quarters: bool,
}

impl Turn {
    fn new(about: V3, degrees: f64) -> Turn {
        let quarters = degrees % 90.0 == 0.0;
        let (sin, cos) = degrees.to_radians().sin_cos();
        let (sin, cos) = if quarters { (sin.round(), cos.round()) } else { (sin, cos) };
        Turn { about, sin, cos, quarters }
    }

    fn vector(&self, v: V3) -> V3 {
        [self.cos * v[0] - self.sin * v[1], self.sin * v[0] + self.cos * v[1], v[2]].map(tidy)
    }

    fn point(&self, p: V3) -> V3 {
        let to = self.vector(sub(p, self.about));
        [tidy(self.about[0] + to[0]), tidy(self.about[1] + to[1]), p[2]]
    }

    /// The box along the axes round the box from `min` to `max` turned: that box itself after a
    /// quarter turn.
    fn cuboid(&self, min: &mut V3, max: &mut V3) {
        let corners = [[min[0], min[1]], [max[0], min[1]], [min[0], max[1]], [max[0], max[1]]].map(|c| self.point([c[0], c[1], 0.0]));
        for a in 0..2 {
            min[a] = corners.iter().map(|c| c[a]).fold(f64::INFINITY, f64::min);
            max[a] = corners.iter().map(|c| c[a]).fold(f64::NEG_INFINITY, f64::max);
        }
    }

    fn zone(&self, shape: &mut ZoneShape) {
        match shape {
            ZoneShape::Sphere { centre, .. } => *centre = self.point(*centre),
            ZoneShape::Cylinder { centre, axis, .. } => (*centre, *axis) = (self.point(*centre), self.vector(*axis)),
            ZoneShape::Box { min, max } => self.cuboid(min, max),
        }
    }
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

impl Part {
    /// The bearing of the wind along +X past the part as it stands; none when it stands in a frame.
    fn wind_from(&self) -> Option<f64> {
        let drawn = match self.source {
            PartSource::Buildings { wind_from: Some(b), .. } => turn_into_wind(b),
            _ => 0.0,
        };
        self.placement.frame.is_none().then(|| wind_past(drawn + self.placement.rotate[2]))
    }
}

impl Case {
    /// Where the wind comes from, degrees clockwise from north from 0 up to 360, in a wind tunnel
    /// with a wind profile at its inlet: as the parts stand, each drawn with north along +Y. None in
    /// another case, for a wind that does not run along +X, and when the parts do not agree on where
    /// north is.
    pub fn wind_from(&self) -> Option<f64> {
        let inlet = self.setup.regions.get(0).and_then(main_inlet).filter(|b| b.wind.is_some() && b.direction_frame.is_none())?;
        let along_x = inlet_velocity(inlet).is_some_and(|(_, d)| d[0] > 1.0 - 1e-9);
        if !along_x || !self.is_tunnel_region() {
            return None;
        }
        let mut parts = self.tunnel.parts.iter().map(Part::wind_from);
        // (one file, not placed by the case yet, is as it was drawn)
        let Some(first) = parts.next() else { return Some(wind_past(0.0)) };
        first.filter(|b| parts.all(|p| p == Some(*b)))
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
        if let Some(b) = self.setup.bodies.get(0) {
            return stays("body", &b.name);
        }
        if let Some(p) = self.derived_parts.iter().find(|p| matches!(p.shape, PartShape::Stl { .. })) {
            return stays("derived part", &p.name);
        }
        // trees are turned; a fan or a filter has directions too
        if let Some(z) = self.setup.regions.iter().flat_map(|r| r.zones.iter()).find(|z| !matches!(z.model, ZoneModel::Vegetation(_))) {
            return stays("zone", &z.name);
        }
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
        let turn = Turn::new(stand[self.tunnel.parts.iter().position(map).unwrap_or(0)], degrees);
        if !turn.quarters {
            // cells or trees in the corners of the box round a turned box are not where they were
            let zones = self.setup.regions.iter().flat_map(|r| r.zones.iter()).filter(|z| matches!(z.shape, ZoneShape::Box { .. })).map(|z| ("zone", &z.name));
            let boxes = self.derived_parts.iter().filter(|p| matches!(p.shape, PartShape::Cuboid { .. })).map(|p| ("derived part", &p.name));
            if let Some((what, name)) = zones.chain(boxes).next() {
                return Err(format!("{what} \"{name}\" is a box along X and Y, which can only be turned by quarter turns: the wind can come from {} here", quarters(was)));
            }
        }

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
        for p in &mut self.derived_parts.0 {
            match &mut p.shape {
                PartShape::Point { at } => *at = turn.point(*at),
                PartShape::Line { from, to, .. } | PartShape::Cylinder { from, to, .. } => (*from, *to) = (turn.point(*from), turn.point(*to)),
                PartShape::Sphere { centre, .. } => *centre = turn.point(*centre),
                PartShape::Cuboid { min, max } => turn.cuboid(min, max),
                PartShape::Grid { origin, u, v, .. } => (*origin, *u, *v) = (turn.point(*origin), turn.vector(*u), turn.vector(*v)),
                // cuts through the whole flow stay with the wind
                PartShape::Plane { .. } | PartShape::Isosurface { .. } | PartShape::Threshold { .. } | PartShape::Stl { .. } => {}
            }
        }
        self.setup.regions.0.iter_mut().flat_map(|r| &mut r.zones.0).for_each(|z| turn.zone(&mut z.shape));
        for m in &mut self.meshes.0 {
            if let MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } = &mut m.kind {
                zones.iter_mut().for_each(|z| turn.zone(&mut z.shape));
            }
        }
        Ok(())
    }

    /// Take over from `other`, a case of the same site, how everything on the site stands: all that
    /// [`Case::turn_to_wind_from`] changes and a run reads.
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
        for r in &mut self.setup.regions.0 {
            let Some(o) = other.setup.regions.by_name(&r.name) else { continue };
            r.zones.0.iter_mut().for_each(|z| z.shape = o.zones.by_name(&z.name).unwrap_or(z).shape.clone());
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

/// The four bearings a quarter turn or more from `bearing`, in words: "0°, 90°, 180° or 270°".
fn quarters(bearing: f64) -> String {
    let mut all = [0.0, 90.0, 180.0, 270.0].map(|q| wind_past(bearing + q - 270.0));
    all.sort_by(f64::total_cmp);
    format!("{}°, {}°, {}° or {}°", all[0], all[1], all[2], all[3])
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
        assert_eq!((&told.tunnel.parts, &told.reports), (&c.tunnel.parts, &c.reports));
    }

    /// Trees and the mesh's zones turn with the site, a box of trees by quarter turns only.
    #[test]
    fn zones_turn_with_the_site_where_they_can() {
        use fluidcraft_case::setup::MeshZone;
        use fluidcraft_case::zones::PhysicsZone;
        let mut c = site();
        let zone = |min: V3, max: V3| ZoneShape::Box { min, max };
        let trees = PhysicsZone {
            name: "Hedge".into(),
            shape: zone([4.0, 0.0, 0.0], [6.0, 20.0, 2.0]),
            model: ZoneModel::Vegetation(Default::default()),
            refine: Default::default(),
            provenance: Default::default(),
        };
        c.setup.regions.0[0].zones.add(trees);
        c.turn_to_wind_from(0.0, &centre).unwrap();
        assert_eq!(c.setup.regions.0[0].zones.0[0].shape, zone([10.0, -6.0, 0.0], [30.0, -4.0, 2.0]), "west of the house is to the right of a north wind");
        let e = c.turn_to_wind_from(45.0, &centre).unwrap_err();
        assert!(e.contains("\"Hedge\" is a box") && e.contains("0°, 90°, 180° or 270°"), "{e}");
        assert_eq!(c.wind_from(), Some(0.0), "and nothing turned");

        let mut c = site();
        let fine = MeshZone { name: "Yard".into(), shape: zone([24.0, 8.0, 0.0], [28.0, 12.0, 2.0]), size: 0.2 };
        let zones = |c: &mut Case| match &mut c.meshes.0.iter_mut().find(|m| m.kind.describe() == "Automated mesh (FV)").unwrap().kind {
            MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } => std::mem::take(zones),
            _ => unreachable!(),
        };
        zones(&mut c);
        if let MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } = &mut c.meshes.0.iter_mut().find(|m| m.kind.describe() == "Automated mesh (FV)").unwrap().kind
        {
            zones.push(fine);
        }
        c.turn_to_wind_from(225.0, &centre).unwrap();
        let ZoneShape::Box { min, max } = zones(&mut c)[0].shape else { unreachable!() };
        // 4 m × 4 m turned by 45° fills 5.66 m × 5.66 m
        assert!([0, 1].iter().all(|&a| (max[a] - min[a] - 4.0 * 2f64.sqrt()).abs() < 1e-6), "{min:?} {max:?}");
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
        // a smoke source has a place of its own
        let v =
            serde_json::json!([[{"name": "Tunnel", "zones": null, "sources": [{"name": "Chimney", "shape": {"type": "sphere", "centre": [1.0, 2.0, 3.0], "radius": 0.5}}]}], []]);
        assert_eq!(placed(&v, "the case"), Some("Chimney"));
    }
}
