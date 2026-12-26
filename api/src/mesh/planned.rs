// SPDX-License-Identifier: AGPL-3.0-or-later
//! About how many cells an automated mesh will have, from its plan alone, so what a run will cost
//! is known before there is a mesh ([`crate::cost`]).
//!
//! The mesher lays root cells of about the base size over the fluid box and halves them until they
//! are as small as the parts, the wake and the zones ask for, with a number of cells of each size
//! before the size doubles. So the count follows from how much of the box lies within reach of
//! each size: around every part, wake box and zone a shell that widens with the size, as far as
//! the sides of the box. Far from a small part that shell is much larger than the part's surface.
//!
//! A mesh of the fluid inside the parts has cells of the base size from wall to wall, and finer ones
//! by the walls of narrow passages and by small openings ([`inside`]).

use fluidcraft_fv::auto_mesh::inside::Within;
use fluidcraft_fv::auto_mesh::{cells_per_cube, MeshPlan};
use fluidcraft_mesh::octree::OctreeSpec;
use fluidcraft_mesh::V3;

/// Wall faces of the finished mesh to a surface cell's face, about: a small cut cell joins its
/// neighbour, and a flat side on a plane of the grid can have cells of twice the size. Measured
/// 0.54 to 1.03 on a ball, a rod, a car, a house, a bracket and a turned box.
const WALL_FACES: f64 = 0.8;

/// The most times the base size is halved.
const HALVINGS: i32 = 20;

/// What asks for cells of a size of its own.
struct Source {
    /// That size, m.
    size: f64,
    lo: V3,
    hi: V3,
    /// The volume it fills with cells itself, m³: a wake box or a zone does, a part is solid.
    inside: f64,
    /// Its sides as seen along X, Y and Z, from both ends, m²: what the first cells stand on.
    sides: f64,
}

impl Source {
    /// A wake box or a zone.
    fn filled(size: f64, (lo, hi): (V3, V3), inside: f64) -> Source {
        let [x, y, z] = [0, 1, 2].map(|a| hi[a] - lo[a]);
        Source { size, lo, hi, inside, sides: 2.0 * (x * y + y * z + z * x) }
    }

    /// Its cell size as the base size halved so many times.
    fn halvings(&self, base: f64) -> i32 {
        halvings(base, self.size)
    }

    /// Where the fluid box `min` to `max` has cells of 2^`m` times this size or finer for it, with
    /// `buffer` cells of each size.
    fn within(&self, min: V3, max: V3, m: i32, buffer: f64) -> Region {
        let d = reach(self.size, m, buffer);
        let l: V3 = [0, 1, 2].map(|a| self.hi[a] - self.lo[a]);
        let grown = volume(l.map(|x| x + 2.0 * d)).max(f64::MIN_POSITIVE);
        let around = self.inside + self.sides * d + 4.0 * (l[0] + l[1] + l[2]) * d * d + 8.0 * d * d * d;
        let lo = [0, 1, 2].map(|a| (self.lo[a] - d).max(min[a]));
        let hi = [0, 1, 2].map(|a| (self.hi[a] + d).min(max[a]));
        let fill = around.min(grown) / grown;
        Region { lo, hi, fill, volume: fill * volume([0, 1, 2].map(|a| hi[a] - lo[a])) }
    }
}

/// A part of the fluid box: the box around it, how much of that it fills, and its volume.
struct Region {
    lo: V3,
    hi: V3,
    fill: f64,
    volume: f64,
}

impl Region {
    /// How much of this region lies outside `other`.
    fn outside(&self, other: &Region) -> f64 {
        let shared = volume([0, 1, 2].map(|a| self.hi[a].min(other.hi[a]) - self.lo[a].max(other.lo[a])));
        let own = volume([0, 1, 2].map(|a| self.hi[a] - self.lo[a]));
        1.0 - other.fill * shared / own.max(f64::MIN_POSITIVE)
    }
}

/// Of a box with these sides; 0 when it is inside out.
fn volume(l: V3) -> f64 {
    l.map(|x| x.max(0.0)).iter().product()
}

/// The volume of `regions` together, about: each adds what lies outside those before it.
fn together(regions: &[Region]) -> f64 {
    regions.iter().enumerate().map(|(i, r)| r.volume * regions[..i].iter().map(|x| r.outside(x)).product::<f64>()).sum()
}

/// The base size halved until it is `size` or less: how many times.
fn halvings(base: f64, size: f64) -> i32 {
    (0..HALVINGS).find(|k| base / 2f64.powi(*k) <= size * 1.000_001).unwrap_or(HALVINGS)
}

/// How far from what asks for cells of `size` they and the coarser ones after them reach until they
/// are 2^`m` times as large, with `buffer` cells of each size: whole cells of the next size are
/// halved, so the last ones stand out by half of one.
fn reach(size: f64, m: i32, buffer: f64) -> f64 {
    size * (buffer * (2f64.powi(m + 1) - 2.0) + 2f64.powi(m))
}

fn area(t: &[V3; 3]) -> f64 {
    let edge = |k: usize| -> V3 { [0, 1, 2].map(|a| t[k][a] - t[0][a]) };
    0.5 * fluidcraft_mesh::geom::norm(fluidcraft_mesh::geom::cross(edge(1), edge(2)))
}

/// [`estimate_cells`] of a mesh inside the parts, whose fluid is `w`. The finer cells of its narrow
/// passages are counted, since they are most of a mesh that has any.
fn inside(p: &MeshPlan, w: &Within) -> usize {
    let base = p.base_size.value.max(1e-12);
    let cell = volume(w.cell(p.min, p.max, base)).max(f64::MIN_POSITIVE);
    let buffer = fluidcraft_fv::sea_mesh::buffer_layers(p.growth.value) as f64;
    // the area that asks for each size, by how often the base size is halved
    let mut asks: Vec<(i32, f64)> = vec![];
    let (mut walls, mut prisms) = (0.0, 0.0);
    let local = p.local_refinement();
    for (i, (_, tris)) in p.parts.iter().enumerate().filter(|(i, _)| w.bounds_the_fluid(*i)) {
        let own = p.surfaces.get(i);
        let finer: Vec<(i32, f64)> = local.get(i).into_iter().flatten().map(|(size, t)| (halvings(base, *size), t.iter().map(|&k| area(&tris[k])).sum())).collect();
        let all: f64 = tris.iter().map(area).sum();
        let rest = (all - finer.iter().map(|f| f.1).sum::<f64>()).max(0.0);
        let of_it = finer.into_iter().chain([(halvings(base, own.map_or(p.surface_size.value, |o| o.size)), rest)]);
        for (k, area) in of_it {
            if own.is_none_or(|o| o.layers) {
                prisms += WALL_FACES * area / (base / 2f64.powi(k)).powi(2) * p.prism_layers.value as f64;
            }
            asks.push((k, area));
        }
        walls += all;
    }
    // of the fluid what lies within `d` of `area` of its walls, in a round passage as wide as the mean
    let wide = 4.0 * w.volume / walls.max(f64::MIN_POSITIVE);
    let along = |area: f64, d: f64| area * (d.min(0.5 * wide) - d.min(0.5 * wide).powi(2) / wide);
    let zones: Vec<(i32, f64)> = p.all_zones().map(|z| (halvings(base, z.size), z.volume())).collect();
    let (mut cells, mut finer) = (0.0, 0.0);
    for k in (1..=asks.iter().chain(&zones).map(|a| a.0).max().unwrap_or(0)).rev() {
        let near = asks.iter().filter(|a| a.0 >= k).map(|&(n, area)| along(area, reach(base / 2f64.powi(n), n - k, buffer)));
        let in_zones = zones.iter().filter(|z| z.0 >= k).map(|z| z.1);
        let all = near.chain(in_zones).sum::<f64>().clamp(finer, w.volume.max(finer));
        cells += (all - finer) / cell * 8f64.powi(k);
        finer = all;
    }
    (cells + (w.volume - finer).max(0.0) / cell + prisms).round() as usize
}

/// About how many cells the automated mesh of `p` will have, without meshing: within 30 % on the
/// parts it was measured on. Around the parts, finer cells for the curvature of a surface or a
/// narrow gap are not counted.
pub fn estimate_cells(p: &MeshPlan) -> usize {
    if let Some(w) = &p.inside {
        return inside(p, w);
    }
    let base = p.base_size.value.max(1e-12);
    let grid = OctreeSpec::new(p.min, p.max, base);
    let buffer = fluidcraft_fv::sea_mesh::buffer_layers(p.growth.value) as f64;
    // the advancing layer mesher lays even triangles of the size asked for, and cubes a little larger
    let own_wall = p.controls.mesher == fluidcraft::case::Mesher::AdvancingLayers;
    let longer = if own_wall { fluidcraft_mesh::advancing::longer(p.min, p.max, base) } else { 1.0 };
    let mut sources: Vec<Source> = vec![];
    let mut prisms = 0.0;
    for (i, (_, tris)) in p.parts.iter().enumerate().filter(|(_, part)| !part.1.is_empty()) {
        let own = p.surfaces.get(i);
        let asked = own.map_or(p.surface_size.value, |o| o.size);
        let size = longer * asked;
        let (mut lo, mut hi, mut area, mut seen) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3], 0.0, [0.0; 3]);
        for t in tris {
            let edge = |k: usize| -> V3 { [0, 1, 2].map(|a| t[k][a] - t[0][a]) };
            let n = fluidcraft_mesh::geom::cross(edge(1), edge(2)).map(|x| 0.5 * x);
            area += fluidcraft_mesh::geom::norm(n);
            for a in 0..3 {
                seen[a] += n[a].abs();
                lo[a] = t.iter().map(|q| q[a]).fold(lo[a], f64::min);
                hi[a] = t.iter().map(|q| q[a]).fold(hi[a], f64::max);
            }
        }
        let sides: f64 = seen.iter().sum();
        if own.is_none_or(|o| o.layers) && sides > 0.0 {
            let h = grid.cell_size(size);
            let faces: f64 = (0..3).map(|a| seen[a] / (h[(a + 1) % 3] * h[(a + 2) % 3])).sum::<f64>() * area / sides;
            // a point of an even mesh of triangles has 0.87 of a square cell to itself
            let walls = if own_wall { 1.15 * area / asked.powi(2) } else { WALL_FACES * faces };
            prisms += walls * p.prism_layers.value as f64;
        }
        // the surfaces of one size are one body, or stand close
        match sources.iter_mut().find(|s| s.size == size) {
            Some(s) => {
                s.sides += sides;
                for a in 0..3 {
                    (s.lo[a], s.hi[a]) = (s.lo[a].min(lo[a]), s.hi[a].max(hi[a]));
                }
            }
            None => sources.push(Source { size, lo, hi, inside: 0.0, sides }),
        }
    }
    sources.extend(p.wake_boxes().into_iter().map(|(lo, hi)| Source::filled(longer * p.wake_size.value, (lo, hi), volume([0, 1, 2].map(|a| hi[a] - lo[a])))));
    sources.extend(p.all_zones().map(|z| Source::filled(longer * z.size, z.bounds(), z.volume())));
    let whole = volume([0, 1, 2].map(|a| p.max[a] - p.min[a]));
    // from the finest size up, each takes what lies outside the sizes before it
    let (mut cubes, mut finer) = (0.0, 0.0);
    for k in (1..=sources.iter().map(|s| s.halvings(base)).max().unwrap_or(0)).rev() {
        let (mut regions, mut cells) = (vec![], 0.0);
        for s in sources.iter().filter(|s| s.halvings(base) >= k) {
            let m = s.halvings(base) - k;
            let r = s.within(p.min, p.max, m, buffer);
            cells += r.volume / volume(grid.cell_size(s.size * 2f64.powi(m)));
            regions.push(r);
        }
        let sum: f64 = regions.iter().map(|r| r.volume).sum();
        if sum > 0.0 {
            let all = together(&regions).clamp(finer, whole.max(finer));
            cubes += (all - finer) * cells / sum;
            finer = all;
        }
    }
    cubes += (whole - finer).max(0.0) / volume(grid.cell_size(base * 2.0)).max(f64::MIN_POSITIVE);
    // the cubes of the octree; the other meshers cut them into tetrahedra (12 and a bit to a cube,
    // where the cut and the bodies take some away) or make a polyhedron at each cube's centre and
    // corner (2.3 to a cube, as measured); the prism layers add a few per cent more, not counted
    match p.controls.mesher {
        fluidcraft::case::Mesher::Trimmed => (cubes + prisms).round() as usize,
        fluidcraft::case::Mesher::AdvancingLayers => (cells_per_cube(p.controls.mesher) * cubes + prisms).round() as usize,
        mesher => (cells_per_cube(mesher) * cubes).round() as usize,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regions_that_overlap_count_once_and_one_more_never_makes_less() {
        let region = |lo: V3, hi: V3, fill: f64| Region { lo, hi, fill, volume: fill * volume([0, 1, 2].map(|a| hi[a] - lo[a])) };
        let whole = region([0.0; 3], [2.0; 3], 1.0);
        let inner = region([0.5; 3], [1.5; 3], 1.0);
        let half_out = region([1.0, 0.0, 0.0], [3.0, 2.0, 2.0], 1.0);
        assert_eq!(together(&[whole, inner]), 8.0);
        let whole = region([0.0; 3], [2.0; 3], 1.0);
        assert_eq!(together(&[whole, half_out]), 12.0);
        // three that share a middle: what all of them share is not taken away twice
        let three = [region([0.0; 3], [2.0; 3], 0.8), region([0.5; 3], [1.5; 3], 1.0), region([0.6; 3], [1.4; 3], 1.0)];
        assert!(together(&three) >= together(&three[..2]) && together(&three) < 8.0);
        // one with nothing of it in the box adds nothing
        assert_eq!(together(&[region([0.0; 3], [2.0; 3], 1.0), region([5.0; 3], [4.0; 3], 1.0)]), 8.0);
    }

    #[test]
    fn a_shell_ends_at_the_sides_of_the_fluid_box() {
        // a 1 m wake box with 0.25 m cells, one of each size round it
        let s = Source::filled(0.25, ([0.0; 3], [1.0; 3]), 1.0);
        assert_eq!((s.halvings(1.0), s.halvings(0.25)), (2, 0));
        let clip = |lo: f64, hi: f64, m: i32| s.within([lo; 3], [hi; 3], m, 1.0);
        // its own cells stand out by half the next size, 0.25 m; those of 0.5 m by another 0.75 m
        assert!((clip(-10.0, 10.0, 0).volume - 1.5f64.powi(3)).abs() < 1e-9);
        assert!((clip(-10.0, 10.0, 1).volume - 3.0f64.powi(3)).abs() < 1e-9);
        assert!((clip(0.0, 1.0, 1).volume - 1.0).abs() < 1e-9);
        assert_eq!(clip(20.0, 30.0, 1).volume, 0.0);
    }
}
