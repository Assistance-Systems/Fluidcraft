// SPDX-License-Identifier: AGPL-3.0-or-later
//! A case on a turntable: its parts, zones and probes turned together about the vertical, while the domain
//! round them, its inlet and its ground stay. This is how a wind tunnel tries the wind from every direction on a
//! model of a town, and what a study of the wind around buildings runs ([`fluidcraft_case::wind_comfort`]).

use crate::case::{Case, MeshKind, PolySource, ReportKind};
use crate::geometry::V3;
use crate::parts::{Pivot, Placement};
use fluidcraft_case::setup::turned_by;
use std::path::Path;

/// A case that can be turned ([`Turntable::at`]).
#[derive(Clone, Debug)]
pub struct Turntable {
    case: Case,
    /// For each part, the point its placement turns it about, in the part's own coordinates.
    pivots: Vec<V3>,
    /// The points of the parts as they stand in the case, m.
    points: Vec<V3>,
}

/// Why the parts of `case` cannot be turned while the rest stays, if they cannot.
pub fn problem(case: &Case) -> Option<String> {
    let mesh = case.active_mesh().map(|m| &m.kind);
    Some(match mesh {
        _ if !case.is_tunnel_region() => "the case is not a wind tunnel's, so there is no wind along X to turn its parts in".into(),
        _ if case.fluid_inside() => "the fluid is inside the parts: there is no wind around them".into(),
        _ if case.tunnel.parts.is_empty() => "the case has no parts to turn".into(),
        _ if !case.setup.bodies.is_empty() => "the case has bodies that move, which are placed in the axes of the domain".into(),
        Some(MeshKind::Polyhedral { source: PolySource::File { .. } }) => "the mesh is read from a file, with the parts in it as they stand: use the lattice or an automated mesh".into(),
        Some(MeshKind::Polyhedral { source: PolySource::Block { .. } }) => "the mesh is a block without the parts in it: use the lattice or an automated mesh".into(),
        _ => return None,
    })
}

impl Turntable {
    /// Put `case` on a turntable. The parts are made once, to find what they turn about and how much room they
    /// take.
    pub fn new(case: &Case) -> Result<Turntable, String> {
        if let Some(p) = problem(case) {
            return Err(p);
        }
        let mut case = case.clone();
        if let Some(p) = case.resolve_frames().into_iter().next() {
            return Err(p);
        }
        let (mut pivots, mut points) = (vec![], vec![]);
        for p in &case.tunnel.parts {
            let own = crate::parts::Part { placement: Placement::default(), ..p.clone() }.surface(Path::new("."))?;
            let pivot = match p.placement.pivot {
                Pivot::Origin => [0.0; 3],
                Pivot::Centre => {
                    let (lo, hi) = own.aabb();
                    [0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a]))
                }
            };
            points.extend(own.tris.iter().flatten().map(|v| p.placement.apply_about(*v, pivot)));
            pivots.push(pivot);
        }
        if points.is_empty() {
            return Err("the case's parts have no surface to turn".into());
        }
        Ok(Turntable { case, pivots, points })
    }

    /// The case as it stands, with what a frame places placed along the global axes, which is where the parts are.
    pub fn case(&self) -> &Case {
        &self.case
    }

    /// The box round the parts turned `degrees`, from corner to corner, m.
    pub fn bounds(&self, degrees: f64) -> (V3, V3) {
        let mut b = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in &self.points {
            let v = turned_by(*p, degrees);
            for a in 0..3 {
                b.0[a] = b.0[a].min(v[a]);
                b.1[a] = b.1[a].max(v[a]);
            }
        }
        b
    }

    /// The case with its parts, its physics zones, its zones of finer cells, its probes and its derived parts turned
    /// `degrees` about the vertical through the origin, x towards y. A lattice keeps the size of its
    /// cells. The domain has the same room round the parts, whose box is another now.
    pub fn at(&self, degrees: f64) -> Case {
        let mut c = self.case.clone();
        let by = |v: V3| turned_by(v, degrees);
        for (p, pivot) in c.tunnel.parts.iter_mut().zip(&self.pivots) {
            let on = by([0, 1, 2].map(|a| pivot[a] + p.placement.translate[a]));
            p.placement = Placement { translate: [0, 1, 2].map(|a| on[a] - pivot[a]), ..p.placement.turned(2, degrees) };
        }
        for z in c.setup.regions.0.iter_mut().flat_map(|r| r.zones.0.iter_mut()) {
            *z = z.turned(degrees);
        }
        for d in c.derived_parts.0.iter_mut() {
            d.shape = d.shape.turned(degrees);
        }
        for r in c.reports.0.iter_mut() {
            if let ReportKind::Probe { at, .. } = &mut r.kind {
                *at = by(*at);
            }
        }
        let across = |degrees: f64| {
            let (lo, hi) = self.bounds(degrees);
            (hi[1] - lo[1]).max(hi[2] - lo[2])
        };
        let stretch = across(degrees) / across(0.0);
        // (as far as before round the buildings and behind them, which is given in their breadth)
        let r = &mut c.tunnel.refinement;
        (r.margin, r.wake) = (r.margin / stretch, r.wake / stretch);
        for m in c.meshes.0.iter_mut() {
            match &mut m.kind {
                // (as many as the boxes of finer cells can halve, or theirs would be larger than before)
                MeshKind::Lattice { cells } => {
                    let whole = 1 << c.tunnel.refinement.levels_for(*cells);
                    *cells = ((*cells as f64 * stretch / whole as f64).round() as usize).max(1) * whole;
                }
                MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } => zones.iter_mut().for_each(|z| z.shape = z.shape.turned(degrees)),
                MeshKind::Polyhedral { .. } => {}
            }
        }
        c.sync_setup();
        c
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parts::{Part, PartSource};
    use crate::tunnel::{level_grids, RefineMode, RefineOpts};
    use fluidcraft_case::scene::{DerivedPart, PartShape};
    use fluidcraft_case::setup::{MeshZone, ZoneShape};
    use fluidcraft_case::vegetation::Vegetation;
    use fluidcraft_case::zones::{PhysicsZone, ZoneModel};

    fn cuboid(name: &str, size: V3, placement: Placement) -> Part {
        Part { name: name.into(), source: PartSource::Box { size }, placement, surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() }
    }

    /// A small town: a tall house turned about its own middle, a low one placed from the origin, and a row of trees.
    fn town() -> Case {
        let mut c = Case::default();
        c.tunnel.parts = vec![
            cuboid("Tower", [8.0, 12.0, 30.0], Placement { translate: [10.0, -4.0, 15.0], rotate: [0.0, 0.0, 20.0], ..Placement::centred() }),
            cuboid("Hall", [20.0, 10.0, 6.0], Placement { translate: [-25.0, 12.0, 3.0], ..Placement::default() }),
        ];
        c.sync_setup();
        let trees = ZoneShape::Box { min: [-5.0, 20.0, 0.0], max: [25.0, 24.0, 9.0] };
        c.setup.regions.0[0].zones.0.push(PhysicsZone { name: "Trees".into(), shape: trees, model: ZoneModel::Vegetation(Vegetation::default()), refine: Default::default(), provenance: Default::default() });
        c.derived_parts.0.push(DerivedPart::new("Square", PartShape::Point { at: [3.0, 4.0, 1.75] }));
        c
    }

    fn points(c: &Case) -> Vec<V3> {
        crate::tunnel::read_part(&c.tunnel_opts()).unwrap().into_iter().flatten().collect()
    }

    #[test]
    fn the_whole_town_turns_as_one() {
        let c = town();
        let table = Turntable::new(&c).unwrap();
        let as_it_stands = points(&c);
        for degrees in [0.0, 30.0, 90.0, 217.0, -45.0] {
            let t = table.at(degrees);
            let now = points(&t);
            assert_eq!(now.len(), as_it_stands.len());
            for (a, b) in as_it_stands.iter().zip(&now) {
                let to = turned_by(*a, degrees);
                assert!((0..3).all(|k| (to[k] - b[k]).abs() < 1e-9), "{degrees}: {to:?} is at {b:?}");
            }
            let (lo, hi) = table.bounds(degrees);
            for k in 0..3 {
                let (a, b) = now.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p[k]), b.max(p[k])));
                assert!((a - lo[k]).abs() < 1e-9 && (b - hi[k]).abs() < 1e-9);
            }
            assert_eq!(t.setup.regions.0[0].zones.0[0].shape, c.setup.regions.0[0].zones.0[0].shape.turned(degrees));
            assert_eq!(t.derived_parts.0[0].shape, PartShape::Point { at: turned_by([3.0, 4.0, 1.75], degrees) });
            // the wind and its domain stay
            assert_eq!(t.setup.regions.0[0].domain, c.setup.regions.0[0].domain);
            assert_eq!(t.setup.regions.0[0].boundaries, c.setup.regions.0[0].boundaries);
        }
        // nothing changes with a turn of nothing
        assert_eq!(table.at(0.0).tunnel.cells, c.tunnel.cells);
    }

    #[test]
    fn a_lattice_keeps_its_cells_and_a_mesh_its_zones() {
        let mut c = town();
        let size = |c: &Case| {
            let p = points(c);
            [0, 1, 2].map(|k| p.iter().map(|v| v[k]).fold(f64::NEG_INFINITY, f64::max) - p.iter().map(|v| v[k]).fold(f64::INFINITY, f64::min))
        };
        c.meshes.0[0].kind = MeshKind::Lattice { cells: 120 };
        let dx = |c: &Case| crate::tunnel::layout(size(c), c.tunnel_opts().cells, None, None).1;
        let table = Turntable::new(&c).unwrap();
        for degrees in [30.0, 60.0, 90.0, 135.0] {
            let t = table.at(degrees);
            assert!((dx(&t) / dx(&c) - 1.0).abs() < 0.01, "{degrees}: {} m, {} m before", dx(&t), dx(&c));
        }
        // and the smallest of them where there are boxes of finer cells inside each other
        let mut boxes = c.clone();
        boxes.tunnel.refinement = RefineOpts { mode: RefineMode::Fixed, levels: 2, wake: 0.0, ..Default::default() };
        let spacings = |c: &Case| level_grids(size(c), &c.tunnel_opts()).unwrap().iter().map(|g| g.dx).collect::<Vec<_>>();
        let (table, before) = (Turntable::new(&boxes).unwrap(), spacings(&boxes));
        for degrees in [30.0, 60.0, 90.0, 135.0] {
            let now = spacings(&table.at(degrees));
            assert!(now.len() == 3 && now.iter().zip(&before).all(|(a, b)| (a / b - 1.0).abs() < 0.02), "{degrees}: {now:?} m, {before:?} m before");
        }
        let zone = MeshZone { name: "Square".into(), shape: ZoneShape::Box { min: [0.0; 3], max: [10.0, 10.0, 3.0] }, size: 0.5 };
        let automated = MeshKind::Polyhedral { source: PolySource::Automated { base_size: 0.0, prism_layers: 0, zones: vec![zone.clone()], controls: Default::default() } };
        c.meshes.0.push(crate::case::MeshSpec::new("Mesh", automated));
        let t = Turntable::new(&c).unwrap().at(40.0);
        let MeshKind::Polyhedral { source: PolySource::Automated { zones, .. } } = &t.meshes.by_name("Mesh").unwrap().kind else { panic!() };
        assert_eq!(zones[0].shape, zone.shape.turned(40.0));
    }

    #[test]
    fn a_part_in_a_frame_turns_where_the_frame_puts_it() {
        let mut c = town();
        c.setup.frames.0.push(fluidcraft_case::setup::Frame { name: "Site".into(), origin: [5.0, 6.0, 0.0], x: [0.0, 1.0, 0.0], ..fluidcraft_case::setup::Frame::lab() });
        c.tunnel.parts[0].placement.frame = Some("Site".into());
        let mut lab = c.clone();
        assert!(lab.resolve_frames().is_empty());
        let t = Turntable::new(&c).unwrap().at(75.0);
        for (a, b) in points(&lab).iter().zip(points(&t)) {
            let to = turned_by(*a, 75.0);
            assert!((0..3).all(|k| (to[k] - b[k]).abs() < 1e-9));
        }
    }

    #[test]
    fn what_cannot_be_turned_is_told() {
        let mut c = Case::default();
        c.tunnel.parts.clear();
        assert!(Turntable::new(&c).unwrap_err().contains("no parts"));
        let mut c = town();
        let file = MeshKind::Polyhedral { source: PolySource::File { path: "town.msh".into(), unit: crate::parts::LengthUnit::M, thickness_2d: None, surfaces: vec![] } };
        c.meshes.0.push(crate::case::MeshSpec::new("Gmsh", file));
        c.solver.mesh = "Gmsh".into();
        assert!(Turntable::new(&c).unwrap_err().contains("read from a file"));
    }
}
