// SPDX-License-Identifier: AGPL-3.0-or-later
//! Meshes of the inside of a closed part, for heat conduction in solids (conjugate heat
//! transfer).
//!
//! A regular grid of near-cubic cells of about the asked size covers the part's box; the cells
//! whose centre lies inside the part are kept, which leaves a stepped ("castellated") solid, and
//! its stepped surface is snapped onto the part's surface ([`crate::snap`]) the same way the
//! octree mesher snaps the fluid's wall from outside. Staircase cells that touch the surface on
//! two or three sides then get one wall face each ([`crate::merge`]). Boundary faces take the
//! name of the nearest of the part's surfaces, so a part in named faces keeps them, and the
//! solid's boundary lies on the same surface as the fluid mesh's wall around the part: the two
//! meet there, with faces of different sizes, which the conjugate heat transfer coupling maps
//! onto each other.

use crate::build::{build, PatchSpec};
use crate::geom::{add, norm, scale, sub};
use crate::merge::merge_wall_faces;
use crate::search::{Aabb, Bvh, SurfaceIndex};
use crate::snap::{closest_on_triangle, snap, SnapReport};
use crate::{MeshError, PatchKind, PolyMesh, V3};
use std::collections::HashMap;

/// What [`mesh_inside`] made.
#[derive(Clone, Debug)]
pub struct InsideMesh {
    pub mesh: PolyMesh,
    /// The cell size used, m (larger than asked when the asked one would make too many cells).
    pub size: f64,
    /// How well the boundary reached the part's surface.
    pub snap: SnapReport,
    pub warnings: Vec<String>,
}

/// Mesh the inside of the closed solid that `surfaces` (patch name, triangles in metres) bound
/// together, with cells of about `size`, at most about `max_cells` of them (the size grows when
/// the part would need more).
pub fn mesh_inside(
    surfaces: &[(&str, &[[V3; 3]])],
    size: f64,
    max_cells: usize,
) -> Result<InsideMesh, MeshError> {
    let tris: Vec<[V3; 3]> = surfaces
        .iter()
        .flat_map(|(_, t)| t.iter().copied())
        .collect();
    if tris.is_empty() {
        return Err(MeshError::Topology(
            "the solid has no surface to mesh inside".into(),
        ));
    }
    if !(size.is_finite() && size > 0.0) {
        return Err(MeshError::Topology(
            "the solid's cell size must be above zero".into(),
        ));
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in tris.iter().flatten() {
        for a in 0..3 {
            lo[a] = lo[a].min(p[a]);
            hi[a] = hi[a].max(p[a]);
        }
    }
    let ext: V3 = [0, 1, 2].map(|a| hi[a] - lo[a]);
    let largest = ext.iter().copied().fold(0.0, f64::max);
    if ext.iter().any(|e| !(e.is_finite() && *e > 1e-9 * largest)) {
        return Err(MeshError::Topology(
            "the solid's surface is flat: it encloses no volume".into(),
        ));
    }
    let mut warnings = vec![];
    // the box's cell count bounds the inside's; a solid fills at least about half its box
    let mut h = size;
    let count = |h: f64| {
        ext.iter()
            .map(|e| (e / h).round().max(1.0))
            .product::<f64>()
    };
    let limit = 2.0 * max_cells.max(1) as f64;
    if count(h) > limit {
        h *= (count(h) / limit).cbrt();
        while count(h) > limit {
            h *= 1.05;
        }
        warnings.push(format!("the solid's cells were made {:.3} mm instead of {:.3} mm to keep it under about {max_cells} cells", h * 1e3, size * 1e3));
    }
    let n: [usize; 3] = [0, 1, 2].map(|a| (ext[a] / h).round().max(1.0) as usize);
    let d: V3 = [0, 1, 2].map(|a| ext[a] / n[a] as f64);
    let inside = SurfaceIndex::from_triangles(tris, None);
    let centre = |i: usize, j: usize, k: usize| -> V3 {
        [
            lo[0] + (i as f64 + 0.5) * d[0],
            lo[1] + (j as f64 + 0.5) * d[1],
            lo[2] + (k as f64 + 0.5) * d[2],
        ]
    };
    let kept: Vec<[usize; 3]> = {
        use rayon::prelude::*;
        let all: Vec<[usize; 3]> = (0..n[2])
            .flat_map(|k| (0..n[1]).flat_map(move |j| (0..n[0]).map(move |i| [i, j, k])))
            .collect();
        all.into_par_iter()
            .filter(|c| inside.inside(centre(c[0], c[1], c[2])))
            .collect()
    };
    if kept.is_empty() {
        return Err(MeshError::Topology(format!(
            "no cell of {:.3} mm fits inside the solid: it is thinner than its cells (use a smaller cell size) or its surface is not closed",
            h * 1e3
        )));
    }
    // points of the kept cells only
    let mut pid: HashMap<[usize; 3], usize> = HashMap::new();
    let mut points: Vec<V3> = vec![];
    let mut cells: Vec<Vec<Vec<usize>>> = Vec::with_capacity(kept.len());
    for c in &kept {
        let corners = [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ];
        let ids: [usize; 8] = corners.map(|o| {
            let x = [c[0] + o[0], c[1] + o[1], c[2] + o[2]];
            *pid.entry(x).or_insert_with(|| {
                points.push([
                    lo[0] + x[0] as f64 * d[0],
                    lo[1] + x[1] as f64 * d[1],
                    lo[2] + x[2] as f64 * d[2],
                ]);
                points.len() - 1
            })
        });
        cells.push(crate::block::hex_faces(&ids));
    }
    let patches: Vec<PatchSpec> = surfaces
        .iter()
        .map(|(name, _)| PatchSpec::new(*name, PatchKind::Wall))
        .collect();
    let all: Vec<([V3; 3], usize)> = surfaces
        .iter()
        .enumerate()
        .flat_map(|(k, (_, t))| t.iter().map(move |t| (*t, k)))
        .collect();
    let bvh = Bvh::new(all.iter().map(|(t, _)| Aabb::of_points(t.iter())).collect());
    let mut mesh = build(points, &cells, &patches, |_, pts| {
        if surfaces.len() <= 1 {
            return 0;
        }
        let c = scale(
            pts.iter().fold([0.0; 3], |s, &p| add(s, p)),
            1.0 / pts.len() as f64,
        );
        let mut r = 2.0 * d.iter().copied().fold(0.0, f64::max);
        loop {
            let mut best = (f64::INFINITY, 0);
            bvh.query_box(&Aabb { lo: c, hi: c }.inflate(r), |t| {
                let dist = norm(sub(closest_on_triangle(c, &all[t].0), c));
                if dist < best.0 {
                    best = (dist, all[t].1);
                }
            });
            if best.0.is_finite() || r > 1e6 * h {
                return best.1;
            }
            r *= 4.0;
        }
    })?;
    let snapped = snap(&mut mesh, surfaces, 2);
    if snapped.max_gap_ratio > 0.25 {
        warnings.push(format!(
            "the solid's boundary could not reach the part's surface everywhere: {} points stay up to {:.0}% of a cell off it; smaller solid cells help",
            snapped.held_back,
            100.0 * snapped.max_gap_ratio
        ));
    }
    let names: Vec<&str> = surfaces.iter().map(|(n, _)| *n).collect();
    if let Ok((merged, _)) = merge_wall_faces(&mesh, &names) {
        mesh = merged;
    }
    Ok(InsideMesh {
        mesh,
        size: h,
        snap: snapped,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 12 triangles of a box, outward.
    fn box_tris(lo: V3, hi: V3) -> Vec<[V3; 3]> {
        let p = |i: usize| {
            [
                if i & 1 == 0 { lo[0] } else { hi[0] },
                if i & 2 == 0 { lo[1] } else { hi[1] },
                if i & 4 == 0 { lo[2] } else { hi[2] },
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
        quads
            .iter()
            .flat_map(|q| [[p(q[0]), p(q[1]), p(q[2])], [p(q[0]), p(q[2]), p(q[3])]])
            .collect()
    }

    #[test]
    fn a_box_is_meshed_exactly_and_a_sphere_closely() {
        let t = box_tris([0.0, 0.0, 0.0], [0.2, 0.1, 0.05]);
        let m = mesh_inside(&[("Block/surface", &t)], 0.01, 100_000).unwrap();
        assert_eq!(m.mesh.n_cells(), 20 * 10 * 5);
        assert!((m.mesh.volume() - 0.2 * 0.1 * 0.05).abs() < 1e-12);
        let wall = m.mesh.patch("Block/surface").unwrap();
        let area: f64 = wall.faces().map(|f| norm(m.mesh.face_areas()[f])).sum();
        assert!((area - 2.0 * (0.02 + 0.01 + 0.005)).abs() < 1e-12, "{area}");
        // a sphere of radius 0.5 from an icosphere-like triangulation
        let s = crate::implicit::triangulate(
            &|p| crate::implicit::sdf::sphere(p, [0.0; 3], 0.5),
            [-0.6; 3],
            [0.6; 3],
            0.05,
        );
        let m = mesh_inside(&[("Ball/surface", &s)], 0.08, 100_000).unwrap();
        let v = m.mesh.volume();
        let exact = 4.0 / 3.0 * std::f64::consts::PI * 0.125;
        assert!((v / exact - 1.0).abs() < 0.08, "{v} against {exact}");
        let q = crate::quality::check(&m.mesh);
        assert!(q.ok(), "{q:?}");
    }

    /// The sides of a pipe meet its ends in circles, and so do the faces of its mesh: the points that both have are all
    /// on the circle, with room between them.
    #[test]
    fn a_pipe_has_round_ends() {
        let (l, size) = (0.02, 1e-3);
        for (radii, n, turn) in [([0.020, 0.024], 48, 0.0), ([0.024, 0.030], 60, 0.03), ([0.0113, 0.0207], 90, 0.2)] {
            let at = |r: f64, i: usize, z: f64| {
                let a = turn + std::f64::consts::TAU * i as f64 / n as f64;
                [1.0 + r * a.cos(), r * a.sin(), z]
            };
            let quad = |a: V3, b: V3, c: V3, d: V3| [[a, b, c], [a, c, d]];
            let [r0, r1] = radii;
            let around = |f: &dyn Fn(usize, usize) -> Vec<[V3; 3]>| (0..n).flat_map(|i| f(i, (i + 1) % n)).collect::<Vec<_>>();
            let inside = around(&|i, j| quad(at(r0, i, 0.0), at(r0, i, l), at(r0, j, l), at(r0, j, 0.0)).to_vec());
            let outside = around(&|i, j| quad(at(r1, i, 0.0), at(r1, j, 0.0), at(r1, j, l), at(r1, i, l)).to_vec());
            let end = |i, j, z| if z == 0.0 { quad(at(r0, i, z), at(r0, j, z), at(r1, j, z), at(r1, i, z)) } else { quad(at(r0, i, z), at(r1, i, z), at(r1, j, z), at(r0, j, z)) };
            let ends = around(&|i, j| [end(i, j, 0.0), end(i, j, l)].concat());
            let pipe = [("Pipe/inside", &inside[..]), ("Pipe/outside", &outside[..]), ("Pipe/ends", &ends[..])];
            let m = mesh_inside(&pipe, size, 100_000).unwrap();
            let q = crate::quality::check(&m.mesh);
            assert!(q.ok() && q.n_negative_volumes == 0, "{q}");
            let points = |name: &str| -> std::collections::HashSet<usize> { m.mesh.patch(name).unwrap().faces().flat_map(|f| m.mesh.face(f).to_vec()).collect() };
            let x = m.mesh.points();
            for ((name, side), r) in pipe.iter().zip(radii) {
                let area = |t: &[[V3; 3]]| t.iter().map(|t| 0.5 * norm(crate::geom::cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum::<f64>();
                let faces: f64 = m.mesh.patch(name).unwrap().faces().map(|f| norm(m.mesh.face_areas()[f])).sum();
                let rim: Vec<V3> = points(name).intersection(&points("Pipe/ends")).map(|p| x[*p]).collect();
                // the edges of the circles, each a polygon
                let off = |p: V3| {
                    let edge = |i: usize, z: f64| norm(sub(closest_on_triangle(p, &[at(r, i, z), at(r, (i + 1) % n, z), at(r, i, z)]), p));
                    (0..n).flat_map(|i| [edge(i, 0.0), edge(i, l)]).fold(f64::INFINITY, f64::min)
                };
                let farthest = rim.iter().map(|p| off(*p)).fold(0.0, f64::max);
                let nearest = rim.iter().enumerate().flat_map(|(i, p)| rim[..i].iter().map(|o| norm(sub(*o, *p)))).fold(f64::INFINITY, f64::min);
                println!("{name}, {n} corners: {} points on the rims, at most {farthest:e} m off, at least {:.3} cells apart, area {:.4}", rim.len(), nearest / size, faces / area(side));
                assert!(farthest < 1e-9 && nearest > 0.2 * size, "{name}: {farthest} m off, {nearest} m apart");
                assert!((faces / area(side) - 1.0).abs() < 0.01, "{name}: {faces} of {} m2", area(side));
            }
        }
    }
}
