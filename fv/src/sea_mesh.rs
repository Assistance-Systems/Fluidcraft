//! Octree mesh specs from a sea region's mesh plan ([`SeaMesh`]), for lifeboat drops.
//!
//! The plan's automatic (and overridable) values set the sea's size, the free-surface band and
//! the hull zone; this module turns them into [`OctreeSpec`]s:
//!
//! * [`background`]: the sea. Calm water is at z = 0 and the sea is centred on the hull in x
//!   and y. The band `±band` around the water gets cells of `band_cell` vertically and
//!   `4 × band_cell` horizontally (16 times fewer cells than cubes, still well inside the
//!   aspect limit of the band check) over the splash region, two hull lengths around the hull,
//!   or over the whole sea with waves. Away from it the cells double after `buffer_layers`
//!   cells, the octree form of the plan's growth factor (1.2 per layer doubles in about 4).
//!   The column the boat falls through, from the hull down to the band, is refined to the
//!   `background_cell_at_hull_zone` (automatically the hull zone's outer cell size,
//!   `SeaMesh::hull_zone_outer_cell`), so the overset hull mesh always overlaps background cells of a similar size.
//!   Where the boat meets the water (below the hull's lowest point) a sphere of `entry_radius` gets
//!   cubic cells of `entry_cell`: splash makes the surface steep there in every direction.
//! * [`hull_zone`]: the overset mesh around the hull: the hull's box grown by `hull_zone`,
//!   with `hull_cell` on the hull.
//!
//! **Pose.** The mesh is drawn in the hand-off pose ([`hull_in_pose`]), so the band lies level in
//! world coordinates at the start even when the boat is pitched 66°. The whole-domain motion
//! then takes the hand-off state, not the drawn pose, as its reference: the first mesh update is
//! the identity and the mesh turns with the boat from there.

use fluidcraft_case::motion::{RigidBodyState, Transform};
use fluidcraft_case::setup::{SeaMesh, SeaPose};
use fluidcraft_mesh::octree::{FreeSurfaceBand, OctreeSpec, RefinementBox, RefinementSphere, Surface};
use fluidcraft_mesh::search::Aabb;
use fluidcraft_mesh::{PolyMesh, V3};
use fluidcraft_motion::setup::StartPose;

/// Cells of each size before the size doubles, for a geometric growth factor per layer.
pub fn buffer_layers(growth: f64) -> usize {
    fluidcraft_case::setup::buffer_layers_for_growth(growth)
}

/// The hull as drawn (`drawn`, e.g. `StartPose::reference`) moved to the hand-off pose
/// (`start`, e.g. `StartPose::state`).
pub fn hull_in_pose(hull: &[[V3; 3]], drawn: &RigidBodyState, start: &RigidBodyState) -> Vec<[V3; 3]> {
    let t = Transform::between(drawn, start);
    hull.iter().map(|tri| tri.map(|p| t.apply(p))).collect()
}

/// `mesh`, made with the body in pose `drawn`, where it is with the body in pose `start`: every point goes with the body.
pub fn mesh_in_pose(mesh: &mut PolyMesh, drawn: &RigidBodyState, start: &RigidBodyState) {
    if (drawn.pos, drawn.quat) != (start.pos, start.quat) {
        let t = Transform::between(drawn, start);
        mesh.set_points(mesh.points().iter().map(|x| t.apply(*x)).collect());
    }
}

/// The hull in the pose the plan draws the sea around (`sea.pose`): the hand-off pose (`start`,
/// `StartPose::state`) or as drawn (`drawn`, `StartPose::reference`).
pub fn hull_for_sea(sea: &SeaMesh, hull: &[[V3; 3]], drawn: &RigidBodyState, start: &RigidBodyState) -> Vec<[V3; 3]> {
    match sea.pose.value {
        SeaPose::HandOff => hull_in_pose(hull, drawn, start),
        SeaPose::Drawn => hull.to_vec(),
    }
}

/// The point below the hull's lowest point on calm water (z = 0): where the boat enters.
pub fn entry_point(hull: &[[V3; 3]]) -> Option<V3> {
    let p = hull.iter().flatten().min_by(|a, b| a[2].total_cmp(&b[2]))?;
    Some([p[0], p[1], 0.0])
}

fn bounds(hull: &[[V3; 3]]) -> Aabb {
    Aabb::of_points(hull.iter().flatten())
}

/// The background (sea) mesh spec. `hull` is the hull surface at its start position, with calm
/// water at z = 0; the hull is not cut out here (the hull zone mesh carries it).
pub fn background(sea: &SeaMesh, hull: &[[V3; 3]]) -> OctreeSpec {
    let b = bounds(hull);
    let c = if hull.is_empty() { [0.0; 3] } else { b.centre() };
    let l = sea.hull_length.max(0.1);
    let (len, wid) = (sea.domain_length.value, sea.domain_width.value);
    let min = [c[0] - len / 2.0, c[1] - wid / 2.0, -sea.domain_depth.value];
    let max = [c[0] + len / 2.0, c[1] + wid / 2.0, sea.domain_height.value];
    let dz = sea.band_cell.value;
    let mut spec = OctreeSpec::new(min, max, (len / 32.0).max(8.0 * dz));
    spec.buffer_layers = buffer_layers(sea.growth);
    let horizontal = (!sea.waves && !hull.is_empty()).then(|| {
        let r = 2.0 * l;
        [b.lo[0] - r, b.lo[1] - r, b.hi[0] + r, b.hi[1] + r]
    });
    spec.band = Some(FreeSurfaceBand {
        z: 0.0,
        half_thickness: sea.band.value,
        dz,
        dx: 4.0 * dz,
        horizontal,
        wave_height: 0.0,
    });
    if !hull.is_empty() {
        // one outer cell beyond the zone, so the background cells that hold the zone's outer
        // fringe are all inside the box
        let z = sea.hull_zone.value + sea.background_cell_at_hull_zone.value;
        spec.boxes.push(RefinementBox {
            min: [b.lo[0] - z, b.lo[1] - z, (b.lo[2] - z).min(-sea.band.value)],
            max: [b.hi[0] + z, b.hi[1] + z, b.hi[2] + z],
            size: sea.background_cell_at_hull_zone.value,
        });
        if let Some(c) = entry_point(hull) {
            spec.spheres.push(RefinementSphere {
                centre: c,
                radius: sea.entry_radius.value,
                size: sea.entry_cell.value,
            });
        }
    }
    spec
}

/// One mesh for the whole sea with the hull cut out, for whole-domain motion (the whole mesh
/// turns with the boat). The same sea as [`background`] (band, entry sphere, growth) with the
/// hull drawn in the plan's pose ([`hull_for_sea`]) and refined to `hull_cell`; the overset
/// hand-over box is left out. `hull` is as drawn (CG at the body's `cg`), `hull_name` its
/// surface name. Returns the spec and the pose it was drawn in, which is the
/// `WholeDomainMotion` reference. The run engine and Studio both mesh through this.
pub fn whole_domain(
    sea: &SeaMesh,
    hull: &[[V3; 3]],
    hull_name: &str,
    start: &StartPose,
) -> (OctreeSpec, RigidBodyState) {
    let posed = hull_for_sea(sea, hull, &start.reference, &start.state);
    let reference = match sea.pose.value {
        SeaPose::HandOff => start.state,
        SeaPose::Drawn => start.reference,
    };
    let mut spec = background(sea, &posed);
    spec.boxes.clear();
    spec.surfaces.push(Surface {
        name: hull_name.into(),
        triangles: posed,
        size: Some(sea.hull_cell.value),
        remove_inside: true,
    });
    (spec, reference)
}

/// The hull zone (overset) mesh spec around `hull`, which is cut out and named `hull_name`.
pub fn hull_zone(sea: &SeaMesh, hull: &[[V3; 3]], hull_name: &str) -> OctreeSpec {
    let b = bounds(hull).inflate(sea.hull_zone.value);
    let h = sea.hull_cell.value;
    let mut spec = OctreeSpec::new(b.lo, b.hi, sea.hull_zone_outer_cell());
    spec.buffer_layers = buffer_layers(sea.growth);
    spec.surfaces.push(Surface {
        name: hull_name.into(),
        triangles: hull.to_vec(),
        size: Some(h),
        remove_inside: true,
    });
    spec
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::setup::MeshLevel;
    use fluidcraft_mesh::octree::band_warnings;

    #[test]
    fn hull_is_drawn_in_the_handoff_pose() {
        use fluidcraft_case::motion::quat_axis_angle;
        let drawn = RigidBodyState {
            pos: [0.0, 0.0, 30.0],
            ..Default::default()
        };
        let start = RigidBodyState {
            pos: [1.0, 0.0, 20.0],
            quat: quat_axis_angle([0.0, 1.0, 0.0], 66f64.to_radians()),
            ..Default::default()
        };
        let bow = vec![[[4.0, 0.0, 30.0], [4.0, 0.0, 30.0], [4.0, 0.0, 30.0]]];
        let p = hull_in_pose(&bow, &drawn, &start)[0][0];
        // 4 m ahead of the CG, pitched bow down by 66° about +y
        let a = 66f64.to_radians();
        assert!(
            (p[0] - (1.0 + 4.0 * a.cos())).abs() < 1e-9 && (p[2] - (20.0 - 4.0 * a.sin())).abs() < 1e-9,
            "{p:?}"
        );
    }

    #[test]
    fn whole_domain_sea_cuts_the_hull_in_the_handoff_pose() {
        use fluidcraft_case::motion::quat_axis_angle;
        use fluidcraft_mesh::octree::generate;
        use fluidcraft_mesh::quality::check;
        let mut sea = SeaMesh::new(8.0, 4.0, false, MeshLevel::Draft);
        sea.band_cell.set(0.8);
        sea.entry_cell.set(0.8);
        sea.hull_cell.set(0.4);
        sea.refresh();
        // a box hull 8 x 2 x 2 around its CG, drawn level at z = 10
        let (a, b) = ([-4.0, -1.0, 9.0], [4.0, 1.0, 11.0]);
        let c = |i: usize| -> V3 {
            [
                if i & 1 == 0 { a[0] } else { b[0] },
                if i & 2 == 0 { a[1] } else { b[1] },
                if i & 4 == 0 { a[2] } else { b[2] },
            ]
        };
        let quads = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ];
        let hull: Vec<[V3; 3]> = quads
            .iter()
            .flat_map(|q| [[c(q[0]), c(q[1]), c(q[2])], [c(q[0]), c(q[2]), c(q[3])]])
            .collect();
        let reference = RigidBodyState {
            pos: [0.0, 0.0, 10.0],
            ..Default::default()
        };
        let state = RigidBodyState {
            pos: [0.0, 0.0, 3.0],
            quat: quat_axis_angle([0.0, 1.0, 0.0], 1.15),
            ..Default::default()
        };
        let start = StartPose {
            state,
            reference,
            handoff: None,
        };
        let (spec, r) = whole_domain(&sea, &hull, "lifeboat", &start);
        assert_eq!(r.pos, state.pos);
        assert!(spec.boxes.is_empty() && spec.surfaces.len() == 1 && spec.spheres.len() == 1);
        let m = generate(&spec).unwrap();
        let q = check(&m.mesh);
        assert!(q.ok(), "{q}");
        let wall = m.mesh.patches().iter().find(|p| p.name == "lifeboat").unwrap();
        assert!(wall.len > 100);
        // the hull is cut out at the hand-off pose: its centre (the CG) is not in any cell
        let idx = fluidcraft_mesh::search::CellIndex::new(&m.mesh);
        assert!(idx.locate(state.pos).is_none());
        println!("{} cells", q.n_cells);
    }

    #[test]
    fn growth_maps_to_buffer_layers() {
        assert_eq!(buffer_layers(1.2), 4);
        assert_eq!(buffer_layers(2.0), 1);
        assert_eq!(buffer_layers(1.1), 7);
    }

    #[test]
    fn lifeboat_sea_follows_the_plan() {
        let sea = SeaMesh::new(8.0, 32.0, false, MeshLevel::Standard);
        let hull = vec![[[-4.0, -1.5, 32.0], [4.0, -1.5, 32.0], [0.0, 1.5, 35.0]]];
        let s = background(&sea, &hull);
        assert!((s.max[0] - s.min[0] - 144.0).abs() < 1e-9);
        let band = s.band.as_ref().unwrap();
        assert!((band.dz - 0.1).abs() < 1e-12 && (band.half_thickness - 2.4).abs() < 1e-12);
        assert_eq!(s.buffer_layers, 4);
        assert!(band_warnings(&s).is_empty(), "{:?}", band_warnings(&s));
        assert_eq!(s.spheres.len(), 1);
        assert!((s.spheres[0].radius - sea.entry_radius.value).abs() < 1e-12 && s.spheres[0].centre[2] == 0.0);
        assert!((s.spheres[0].size - sea.entry_cell.value).abs() < 1e-12);
        let z = hull_zone(&sea, &hull, "lifeboat");
        // the background around the zone matches the zone's outer cells, also for hand-set values
        assert_eq!(s.boxes[0].size, z.base_size);
        let mut coarse = sea.clone();
        coarse.band_cell.set(0.4);
        coarse.hull_zone.set(6.0);
        coarse.refresh();
        assert_eq!(
            background(&coarse, &hull).boxes[0].size,
            hull_zone(&coarse, &hull, "lifeboat").base_size
        );
        // a hand-set background cell is used as set (the case check warns about the mismatch)
        coarse.background_cell_at_hull_zone.set(1.25);
        assert_eq!(background(&coarse, &hull).boxes[0].size, 1.25);
        assert!((z.surfaces[0].size.unwrap() - 8.0 / 150.0).abs() < 1e-12);
    }
}
