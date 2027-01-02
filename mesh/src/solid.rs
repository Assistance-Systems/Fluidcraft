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
//!
//! What is thinner than a cell has no cell's centre in it, or only here and there: a fin of a heat
//! sink between two rows of centres is not there at all, and leads no heat. So the thickness is
//! measured, straight in from places spread over the part's surface, and cells whose size is
//! automatic ([`CellSize::AtMost`]) are made less across what is thin, along that axis of the grid
//! only. Whatever the size, what is missing in the end is told.

use crate::build::{build, PatchSpec};
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::merge::merge_wall_faces;
use crate::search::{Aabb, Bvh, SurfaceIndex};
use crate::snap::{closest_on_triangle, snap, SnapReport};
use crate::{MeshError, PatchKind, PolyMesh, V3};
use std::collections::HashMap;

/// How large the cells of a solid are to be, m.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CellSize {
    /// This.
    Given(f64),
    /// This, and less across what is thin.
    AtMost(f64),
}

/// The share of a solid's surface that may be thinner than one layer of its cells. At a sharp edge
/// a solid gets thinner until nothing is left, and no cell is small enough for all of that.
const SHARP: f64 = 0.04;

/// The share that may be thinner than two layers. A fin, a sheet or a pipe's wall is as thick all
/// over and gets both. One layer leads the heat along it as well, so where a solid just gets thinner
/// a second one is not worth the cells.
const TAPERED: f64 = 0.1;

/// How much longer than wide a cell may be where one side is made less, where there is room for it.
const SLENDER: f64 = 4.0;

/// The share of a solid's surface with no cells behind it that is told.
const MISSING: f64 = 0.02;

/// The places on a solid's surface at which its thickness is measured.
const PLACES: usize = 20_000;

/// A place on the surface of a solid.
#[derive(Clone, Copy, Debug)]
struct Place {
    at: V3,
    /// The way out of the solid, of unit length.
    out: V3,
    /// How far it is straight through the solid to its other side, m.
    thick: f64,
}

/// Places spread evenly over the surface `tris` of `solid`, each standing for as much of it as the
/// others. Where pieces of a part overlap, the surfaces inside it are left out.
fn places(tris: &[[V3; 3]], solid: &SurfaceIndex) -> Vec<Place> {
    let area = |t: &[V3; 3]| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])));
    let step = tris.iter().map(area).sum::<f64>() / PLACES as f64;
    let mut spots: Vec<(usize, V3)> = Vec::with_capacity(PLACES + 1);
    let mut done = 0.0;
    for (i, t) in tris.iter().enumerate() {
        done += area(t);
        while (spots.len() as f64 + 0.5) * step < done {
            // (the points of Roberts' R2 sequence, folded into the triangle)
            let k = spots.len() as f64;
            let (mut u, mut v) = ((0.5 + 0.754_877_666_246_692_7 * k).fract(), (0.5 + 0.569_840_290_998_053_2 * k).fract());
            if u + v > 1.0 {
                (u, v) = (1.0 - u, 1.0 - v);
            }
            spots.push((i, add(t[0], add(scale(sub(t[1], t[0]), u), scale(sub(t[2], t[0]), v)))));
        }
    }
    let far = solid.bounds().diagonal();
    let beside = 1e-6 * far;
    use rayon::prelude::*;
    spots
        .into_par_iter()
        .filter_map(|(i, at)| {
            let t = &tris[i];
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let n = scale(n, 1.0 / norm(n));
            let into = |out: V3, way: f64| add(at, scale(out, -way));
            let out = [n, scale(n, -1.0)].into_iter().find(|&out| solid.inside(into(out, beside)) && !solid.inside(into(out, -beside)))?;
            // through surfaces that lie inside the solid too
            let mut thick = beside;
            for _ in 0..16 {
                match solid.first_hit(into(out, thick), scale(out, -1.0), far) {
                    Some(on) => thick += on + beside,
                    None => thick = f64::INFINITY,
                }
                if !(thick.is_finite() && solid.inside(into(out, thick))) {
                    break;
                }
            }
            Some(Place { at, out, thick })
        })
        .collect()
}

/// How far a cell with the sides `d` reaches along `n`, m.
fn reach(d: V3, n: V3) -> f64 {
    (0..3).map(|a| d[a] * n[a].abs()).sum()
}

/// Sides of the cells along x, y and z, none above `size` or more than `slender` times longer than
/// wide, with which all but a share of the `places` have so many layers of cells behind them (`goals`:
/// layers and that share). With one layer every cell that the middle of a thin place cuts has its
/// centre in the solid, so the cells there hang together. None when `room` says that it makes too many
/// cells.
fn across_what_is_thin(places: &[Place], size: f64, goals: &[(f64, f64)], slender: f64, room: &dyn Fn(V3) -> bool) -> Option<V3> {
    let mut d = [size; 3];
    while room(d) {
        // which side of the cells is too long, over all the places with too few of them
        let too_long = goals.iter().find_map(|&(layers, share)| {
            let (mut thin, mut long) = (0, [0.0; 3]);
            for p in places {
                let cell = reach(d, p.out);
                if layers * cell > p.thick {
                    thin += 1;
                    for a in 0..3 {
                        long[a] += d[a] * p.out[a].abs() / cell;
                    }
                }
            }
            (thin as f64 > share * places.len() as f64).then_some(long)
        });
        let Some(long) = too_long else { return Some(d) };
        let worst = (0..3).fold(0, |w, a| if long[a] > long[w] { a } else { w });
        d[worst] *= 0.95;
        d = d.map(|side| side.min(slender * d[worst]));
    }
    None
}

/// What [`mesh_inside`] made.
#[derive(Clone, Debug)]
pub struct InsideMesh {
    pub mesh: PolyMesh,
    /// The size of the cells along x, y and z, m (larger than asked when the asked one would make too
    /// many cells).
    pub size: V3,
    /// How well the boundary reached the part's surface.
    pub snap: SnapReport,
    pub warnings: Vec<String>,
}

/// The sides of a cell in words: one number for a cube.
pub fn size_text(d: V3) -> String {
    let mm = d.map(|side| format!("{:.3}", 1e3 * side));
    if mm[0] == mm[1] && mm[1] == mm[2] {
        format!("{} mm", mm[0])
    } else {
        format!("{} mm", mm.join(" × "))
    }
}

/// Mesh the inside of the closed solid that `surfaces` (patch name, triangles in metres) bound
/// together, with cells of about `size`, at most about `max_cells` of them (the size grows when
/// the part would need more).
pub fn mesh_inside(
    surfaces: &[(&str, &[[V3; 3]])],
    size: CellSize,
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
    let (CellSize::Given(asked) | CellSize::AtMost(asked)) = size;
    if !(asked.is_finite() && asked > 0.0) {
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
    // the cells of the box, of which those of the solid are the share of it that it fills (taken as at least half)
    let count = |h: V3| (0..3).map(|a| (ext[a] / h[a]).round().max(1.0)).product::<f64>();
    let volume = tris.iter().map(|t| dot(sub(t[0], lo), cross(sub(t[1], t[0]), sub(t[2], t[0]))) / 6.0).sum::<f64>().abs();
    let limit = max_cells.max(1) as f64 / (volume / ext.iter().product::<f64>()).clamp(0.5, 1.0);
    let inside = SurfaceIndex::from_triangles(tris.clone(), None);
    let places = places(&tris, &inside);
    let fitted = match size {
        CellSize::Given(size) => Some([size; 3]),
        // (one layer of longer cells where two are too many)
        CellSize::AtMost(size) => [(2, SLENDER), (1, 2.0 * SLENDER), (1, 8.0 * SLENDER)]
            .into_iter()
            .find_map(|(goals, slender)| across_what_is_thin(&places, size, &[(1.0, SHARP), (2.0, TAPERED)][..goals], slender, &|h| count(h) <= limit)),
    };
    // where even one layer is too many the thin places are lost, and small cells elsewhere bring none of them back
    let mut h = fitted.unwrap_or([asked; 3]);
    let no_room = fitted.is_none() || count(h) > limit;
    if count(h) > limit {
        let wanted = h;
        h = scale(h, (count(h) / limit).cbrt());
        while count(h) > limit {
            h = scale(h, 1.05);
        }
        warnings.push(format!("the solid's cells were made {} instead of {} to keep it under about {max_cells} cells", size_text(h), size_text(wanted)));
    }
    let n: [usize; 3] = [0, 1, 2].map(|a| (ext[a] / h[a]).round().max(1.0) as usize);
    let d: V3 = [0, 1, 2].map(|a| ext[a] / n[a] as f64);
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
            "no cell of {} fits inside the solid: it is thinner than its cells (use a smaller cell size) or its surface is not closed",
            size_text(h)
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
            if best.0.is_finite() || r > 1e6 * d.iter().copied().fold(0.0, f64::max) {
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
    let mut bare = without_cells(&mesh, &places, d);
    if bare.len() as f64 > MISSING * places.len() as f64 {
        // the one of middling thickness speaks for them
        bare.sort_by(|a, b| a.thick.total_cmp(&b.thick));
        let Place { at: [x, y, z], thick, .. } = bare[bare.len() / 2];
        warnings.push(format!(
            "{:.0}% of the solid's surface has no cells behind it, for example at ({x:.4}, {y:.4}, {z:.4}) m, where it is {:.3} mm thick and its cells are {}: what is missing leads no heat; {}",
            100.0 * bare.len() as f64 / places.len() as f64,
            1e3 * thick,
            size_text(d),
            if no_room { "one solid has no room for cells that small, so split the part" } else { "smaller solid cells help" }
        ));
    }
    Ok(InsideMesh {
        mesh,
        size: h,
        snap: snapped,
        warnings,
    })
}

/// The `places` on a solid's surface at which its mesh, of cells with the sides `d`, has no wall:
/// none within half a cell that faces the same way.
fn without_cells(mesh: &PolyMesh, places: &[Place], d: V3) -> Vec<Place> {
    let points = mesh.points();
    let walls: Vec<[V3; 3]> = mesh
        .patches()
        .iter()
        .flat_map(|p| p.faces())
        .flat_map(|f| {
            let face = mesh.face(f);
            (2..face.len()).map(|i| [points[face[0]], points[face[i - 1]], points[face[i]]])
        })
        .collect();
    let bvh = Bvh::new(walls.iter().map(|t| Aabb::of_points(t.iter())).collect());
    use rayon::prelude::*;
    places
        .par_iter()
        .filter(|p| {
            let near = 0.5 * reach(d, p.out);
            let mut found = false;
            bvh.query_box(&Aabb { lo: p.at, hi: p.at }.inflate(near), |i| {
                let t = &walls[i];
                let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                found = found || dot(n, p.out) > 0.5 * norm(n) && norm(sub(closest_on_triangle(p.at, t), p.at)) <= near;
            });
            !found
        })
        .copied()
        .collect()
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
        let m = mesh_inside(&[("Block/surface", &t)], CellSize::Given(0.01), 100_000).unwrap();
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
        let m = mesh_inside(&[("Ball/surface", &s)], CellSize::Given(0.08), 100_000).unwrap();
        let v = m.mesh.volume();
        let exact = 4.0 / 3.0 * std::f64::consts::PI * 0.125;
        assert!((v / exact - 1.0).abs() < 0.08, "{v} against {exact}");
        let q = crate::quality::check(&m.mesh);
        assert!(q.ok(), "{q:?}");
    }

    /// A block fills all of its box, and keeps to the number of cells it may have like a part with holes in it.
    #[test]
    fn a_solid_block_keeps_to_its_number_of_cells() {
        let t = box_tris([0.0; 3], [0.03, 0.03, 0.01]);
        let m = mesh_inside(&[("Block/surface", &t)], CellSize::AtMost(0.2e-3), 20_000).unwrap();
        assert!((15_000..=20_000).contains(&m.mesh.n_cells()), "{}", m.mesh.n_cells());
        assert!(m.warnings.iter().any(|w| w.contains("instead of 0.200 mm to keep it under about 20000 cells")), "{:?}", m.warnings);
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
            let m = mesh_inside(&pipe, CellSize::Given(size), 100_000).unwrap();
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

    /// The surface and the volume of what triangles enclose, m² and m³.
    fn surface_and_volume(t: &[[V3; 3]]) -> (f64, f64) {
        t.iter().fold((0.0, 0.0), |(area, volume), t| {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            (area + 0.5 * norm(n), volume + dot(t[0], n) / 6.0)
        })
    }

    /// A plate of 30 x 30 x 3 mm with six fins on it, 1.5 mm thick, 12 mm high and 4.2 mm apart, turned by
    /// `turn` (rad) about z and then about x.
    fn heat_sink(turn: [f64; 2]) -> Vec<[V3; 3]> {
        let (l, thick, gap) = (0.03, 1.5e-3, 4.2e-3);
        let y = |k: usize| (k / 2) as f64 * (thick + gap) + (k % 2) as f64 * thick;
        let mut tris = vec![];
        let mut quad = |a: V3, b: V3, c: V3, d: V3| tris.extend([[a, b, c], [a, c, d]]);
        // strips across the plate: fin, gap, fin, ..., fin
        for k in 0..11 {
            let (a, b, fin) = (y(k), y(k + 1), k % 2 == 0);
            let levels: &[f64] = if fin { &[0.0, 3e-3, 15e-3] } else { &[0.0, 3e-3] };
            let top = levels[levels.len() - 1];
            quad([0.0, a, 0.0], [0.0, b, 0.0], [l, b, 0.0], [l, a, 0.0]);
            quad([0.0, a, top], [l, a, top], [l, b, top], [0.0, b, top]);
            for z in levels.windows(2) {
                let (c, d) = (z[0], z[1]);
                quad([0.0, a, c], [0.0, a, d], [0.0, b, d], [0.0, b, c]);
                quad([l, a, c], [l, b, c], [l, b, d], [l, a, d]);
                if k == 0 || c > 0.0 {
                    quad([0.0, a, c], [l, a, c], [l, a, d], [0.0, a, d]);
                }
                if k == 10 || c > 0.0 {
                    quad([0.0, b, c], [0.0, b, d], [l, b, d], [l, b, c]);
                }
            }
        }
        let [(s1, c1), (s2, c2)] = turn.map(f64::sin_cos);
        let turned = |p: V3| {
            let (x, y) = (c1 * p[0] - s1 * p[1], s1 * p[0] + c1 * p[1]);
            [x, c2 * y - s2 * p[2], s2 * y + c2 * p[2]]
        };
        tris.into_iter().map(|t| t.map(turned)).collect()
    }

    /// The fins of a heat sink are thinner than the cells that would do for the rest of it: they get cells
    /// of their thickness, whichever way they stand, and none is left out.
    #[test]
    fn a_heat_sink_keeps_its_fins() {
        for turn in [[0.0, 0.0], [0.3, 0.0], [std::f64::consts::FRAC_PI_4, 0.0], [0.5, 0.4]] {
            let t = heat_sink(turn);
            let (area, volume) = surface_and_volume(&t);
            assert!((volume - (0.03 * 0.03 * 3e-3 + 6.0 * 0.03 * 1.5e-3 * 0.012)).abs() < 1e-12, "{volume}");
            let m = mesh_inside(&[("Sink/surface", &t)], CellSize::AtMost(2e-3), 400_000).unwrap();
            let q = crate::quality::check(&m.mesh);
            let walls: f64 = m.mesh.patch("Sink/surface").unwrap().faces().map(|f| norm(m.mesh.face_areas()[f])).sum();
            let (cells, size) = (m.mesh.n_cells(), size_text(m.size));
            println!("{turn:?}: {cells} cells of {size}, {:.4} of the volume, {:.4} of the surface, {:?}", m.mesh.volume() / volume, walls / area, m.warnings);
            assert!((m.mesh.volume() / volume - 1.0).abs() < 0.02, "{turn:?}: {} of {volume} m3", m.mesh.volume());
            assert!((walls / area - 1.0).abs() < 0.02, "{turn:?}: {walls} of {area} m2");
            assert!(q.ok() && q.n_negative_volumes == 0, "{turn:?}: {q}");
            assert!(!m.warnings.iter().any(|w| w.contains("has no cells behind it")), "{turn:?}: {:?}", m.warnings);
        }
    }

    /// Cells of your own that a fin has no room for leave it out, and that is said. Smaller ones have it, and nothing
    /// is said.
    #[test]
    fn what_has_no_cells_is_told() {
        let t = heat_sink([0.0, 0.0]);
        let sink = [("Sink/surface", &t[..])];
        let (area, _) = surface_and_volume(&t);
        let said = |size: f64| {
            let m = mesh_inside(&sink, CellSize::Given(size), 400_000).unwrap();
            let walls: f64 = m.mesh.patch("Sink/surface").unwrap().faces().map(|f| norm(m.mesh.face_areas()[f])).sum();
            println!("{}: {} cells, {:.4} of the surface, {:?}", size_text(m.size), m.mesh.n_cells(), walls / area, m.warnings);
            m.warnings.iter().any(|w| w.contains("has no cells behind it") && w.contains("where it is 1.500 mm thick"))
        };
        assert!(said(2e-3) && said(4e-3));
        assert!(!said(0.75e-3) && !said(1.4e-3));
    }

    /// A wedge gets thinner until nothing is left: its cells follow that a part of the way, and not to the last.
    #[test]
    fn a_sharp_edge_does_not_ask_for_ever_smaller_cells() {
        let (l, w, h) = (0.1, 0.1, 0.02);
        let p = |i: usize| [[0.0, 0.0, 0.0], [l, 0.0, 0.5 * h], [0.0, 0.0, h], [0.0, w, 0.0], [l, w, 0.5 * h], [0.0, w, h]][i];
        let t: Vec<[V3; 3]> = [[0, 1, 2], [3, 5, 4], [0, 3, 4], [0, 4, 1], [1, 4, 5], [1, 5, 2], [0, 2, 5], [0, 5, 3]].map(|t| t.map(p)).to_vec();
        let (_, volume) = surface_and_volume(&t);
        assert!((volume - 0.5 * l * w * h).abs() < 1e-12, "{volume}");
        let m = mesh_inside(&[("Wedge/surface", &t)], CellSize::AtMost(h / 4.0), 400_000).unwrap();
        println!("{} cells of {}, {:.4} of the volume, {:?}", m.mesh.n_cells(), size_text(m.size), m.mesh.volume() / volume, m.warnings);
        assert!(m.mesh.n_cells() < 30_000, "{}", m.mesh.n_cells());
        assert!((m.mesh.volume() / volume - 1.0).abs() < 0.01);
        assert!(m.warnings.is_empty(), "{:?}", m.warnings);
    }
}
