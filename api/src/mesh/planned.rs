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
use fluidcraft_mesh::search::SurfaceIndex;
use fluidcraft_mesh::V3;
use std::collections::BTreeMap;

/// Wall faces of the finished mesh for each surface cell's face that the parts' surface has room
/// for, about. Measured 0.81 on a car, whose wheels stand partly in its body, 0.92 on a ball and a
/// mirror housing, and 1.07 and 1.09 on a wing and a cube.
const WALL_FACES: f64 = 0.95;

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

/// The triangle's normal, as long as its area.
fn normal(t: &[V3; 3]) -> V3 {
    let edge = |k: usize| -> V3 { [0, 1, 2].map(|a| t[k][a] - t[0][a]) };
    fluidcraft_mesh::geom::cross(edge(1), edge(2)).map(|x| 0.5 * x)
}

fn area(t: &[V3; 3]) -> f64 {
    fluidcraft_mesh::geom::norm(normal(t))
}

/// A cell of the mesher's grid, by its number along X, Y and Z among those of its size.
type Cell = [i32; 3];

/// What asks for finer cells than the rest of its part has: the triangles that curve tightly or lie
/// close to others. They lie in strips, such as a wing's nose, or in patches all over, as on the
/// blades of a propeller, and finer cells reach many times their own size past them. So the cells
/// that are halved for them are found as the mesher finds them, and counted.
struct Strips {
    /// The corner of the fluid box, and the largest cells.
    min: V3,
    root: V3,
    /// Of the cells of each size, from the largest, those that are halved, in order.
    halved: Vec<Vec<Cell>>,
}

/// The most points on the triangles that are looked at to find their cells, some tenths of a second of work.
const POINTS: f64 = 2e6;
/// The points on a part's surface that tell how much of it lies in those cells.
const PROBES: f64 = 1e5;
/// The cells of a size that tell how many of them lie in the fluid.
const PICKED: usize = 2000;

impl Strips {
    /// Of the parts of `p`, whose triangles in `local` ask for finer cells than the largest, `root`. None where
    /// none do, or where so many cells lie on them that their own area tells the number.
    fn of(p: &MeshPlan, root: V3, local: &[Vec<(f64, Vec<usize>)>], buffer: f64) -> Option<Strips> {
        let base = p.base_size.value.max(1e-12);
        let mut asks: BTreeMap<i32, Vec<[V3; 3]>> = BTreeMap::new();
        for ((_, tris), finer) in p.parts.iter().zip(local) {
            for (size, which) in finer {
                asks.entry(halvings(base, *size)).or_default().extend(which.iter().map(|&t| tris[t]));
            }
        }
        let longest = |t: &[V3; 3]| (0..3).map(|k| apart(t[k], t[(k + 1) % 3])).fold(0.0, f64::max);
        let points: f64 = asks.iter().map(|(k, tris)| (base / 2f64.powi(*k), tris)).flat_map(|(h, tris)| tris.iter().map(move |t| 2.0 * area(t) / (h * h) + longest(t) / h)).sum();
        let top = *asks.keys().next_back()?;
        if points >= POINTS {
            return None;
        }
        let count = [0, 1, 2].map(|a| ((p.max[a] - p.min[a]) / root[a]).round() as i32);
        let mut s = Strips { min: p.min, root, halved: vec![vec![]; top.max(0) as usize] };
        for (n, tris) in asks.into_iter().filter(|(n, _)| *n > 0) {
            // the cells of twice the size that hold a piece of the triangles
            let mut held: Vec<Cell> = vec![];
            for t in &tris {
                over(t, base / 2f64.powi(n), |x| {
                    let cell = s.cell(n - 1, x);
                    if held.last() != Some(&cell) {
                        held.push(cell);
                    }
                });
            }
            for k in (0..n).rev() {
                held.sort_unstable();
                held.dedup();
                // the coarser ones are halved some way off as well
                let far = (buffer * (1.0 - 0.5f64.powi(n - 1 - k))).round() as i32;
                let most = count.map(|c| c << k);
                let mut near = grown(held.clone(), far);
                near.retain(|c| (0..3).all(|a| (0..most[a]).contains(&c[a])));
                let halved = &mut s.halved[k as usize];
                *halved = both(halved, near.into_iter());
                held.iter_mut().for_each(|c| *c = c.map(|x| x >> 1));
            }
        }
        Some(s)
    }

    /// The cell with `x` in it, of the size that is halved `k` times.
    fn cell(&self, k: i32, x: V3) -> Cell {
        [0, 1, 2].map(|a| ((x[a] - self.min[a]) / self.root[a] * 2f64.powi(k)).floor() as i32)
    }

    /// Where the base size is halved `k` times or more for them.
    fn region(&self, k: i32) -> Option<Region> {
        let cells = self.halved.get(k as usize - 1).filter(|c| !c.is_empty())?;
        let size = self.root.map(|r| r / 2f64.powi(k - 1));
        let end = |a: usize, more: i32, pick: fn(i32, i32) -> i32| self.min[a] + size[a] * cells.iter().map(|c| c[a] + more).reduce(pick).unwrap_or(0) as f64;
        let (lo, hi) = ([0, 1, 2].map(|a| end(a, 0, i32::min)), [0, 1, 2].map(|a| end(a, 1, i32::max)));
        let v = cells.len() as f64 * volume(size);
        Some(Region { lo, hi, fill: v / volume([0, 1, 2].map(|a| hi[a] - lo[a])).max(f64::MIN_POSITIVE), volume: v })
    }

    /// How much of what `fluid` holds has the base size halved `k` times or more for them, m³.
    fn wet(&self, k: i32, fluid: impl Fn(V3) -> bool) -> f64 {
        let Some(cells) = self.halved.get(k as usize - 1).filter(|c| !c.is_empty()) else { return 0.0 };
        let size = self.root.map(|r| r / 2f64.powi(k - 1));
        // some of them all over: they lie in rows, so no even step
        let some = cells.len().min(PICKED);
        let pick = |i: usize| if some == cells.len() { i } else { ((i as f64 * 0.618_033_988_749_895).fract() * cells.len() as f64) as usize };
        let wet = (0..some).filter(|&i| fluid([0, 1, 2].map(|a| self.min[a] + size[a] * (f64::from(cells[pick(i)][a]) + 0.5)))).count();
        volume(size) * cells.len() as f64 * wet as f64 / some as f64
    }

    /// How much of a part's surface gets cells of which size: the base size halved so many times, or
    /// 0 for the part's own, which has it halved `own` times.
    fn walls(&self, tris: &[[V3; 3]], own: i32) -> Vec<(i32, f64)> {
        let all: f64 = tris.iter().map(area).sum();
        let mut on = vec![0usize; self.halved.len() + 1];
        let (mut before, mut probes) = (0.0, 0usize);
        for t in tris {
            before += area(t);
            while (probes as f64) < PROBES * before / all {
                probes += 1;
                // points spread evenly over the triangle
                let (u, v) = ((probes as f64 * 0.754_877_666_246_693).fract(), (probes as f64 * 0.569_840_290_998_053_3).fract());
                let (u, v) = if u + v > 1.0 { (1.0 - u, 1.0 - v) } else { (u, v) };
                let x = [0, 1, 2].map(|a| t[0][a] + u * (t[1][a] - t[0][a]) + v * (t[2][a] - t[0][a]));
                let k = (own..self.halved.len() as i32).rev().find(|&k| self.halved[k as usize].binary_search(&self.cell(k, x)).is_ok());
                on[k.map_or(0, |k| k as usize + 1)] += 1;
            }
        }
        on.into_iter().enumerate().filter(|(_, n)| *n > 0).map(|(k, n)| (k as i32, n as f64 / probes as f64)).collect()
    }
}

/// Points all over the triangle `t`, at most `step` apart, for `at`: on lines across its longest side. So a sliver, such as those
/// along a tube, has no more of them than it is long.
fn over(t: &[V3; 3], step: f64, mut at: impl FnMut(V3)) {
    let side = |k: usize| apart(t[k], t[(k + 1) % 3]);
    let k = (0..3).max_by(|&i, &j| side(i).total_cmp(&side(j))).unwrap_or(0);
    let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
    let long = side(k);
    let between = |p: V3, q: V3, s: f64| [0, 1, 2].map(|i| p[i] + s * (q[i] - p[i]));
    // how far along that side the corner opposite stands
    let foot = (0..3).map(|i| (c[i] - a[i]) * (b[i] - a[i])).sum::<f64>() / (long * long).max(f64::MIN_POSITIVE);
    let lines = (long / step).ceil().max(1.0) as usize;
    for i in 0..lines {
        let s = (i as f64 + 0.5) / lines as f64;
        let end = if s < foot { between(a, c, s / foot) } else { between(b, c, (1.0 - s) / (1.0 - foot).max(f64::MIN_POSITIVE)) };
        let from = between(a, b, s);
        let points = (apart(from, end) / step).ceil().max(1.0) as usize;
        (0..points).for_each(|j| at(between(from, end, (j as f64 + 0.5) / points as f64)));
    }
}

/// The cells of `a` and of `b`, each once, in order as both of them are.
fn both(a: &[Cell], b: impl Iterator<Item = Cell>) -> Vec<Cell> {
    let mut all = Vec::with_capacity(a.len() + b.size_hint().0);
    let mut b = b.peekable();
    for c in a {
        while let Some(before) = b.next_if(|x| x < c) {
            all.push(before);
        }
        b.next_if_eq(c);
        all.push(*c);
    }
    all.extend(b);
    all
}

/// `cells`, which are in order, and all that are at most `far` of them away along X, Y and Z.
fn grown(mut cells: Vec<Cell>, far: i32) -> Vec<Cell> {
    for a in 0..3 {
        let moved = |by: i32| move |c: &Cell| [0, 1, 2].map(|b| if a == b { c[b] + by } else { c[b] });
        // rows of 1, 2, 4 and so on for each; a step along an axis leaves them in order
        let (mut long, whole) = (1, 2 * far + 1);
        while long < whole {
            let more = long.min(whole - long);
            cells = both(&cells, cells.iter().map(moved(more)));
            long += more;
        }
        cells = cells.iter().map(moved(-far)).collect();
    }
    cells
}

fn apart(a: V3, b: V3) -> f64 {
    fluidcraft_mesh::geom::norm([0, 1, 2].map(|k| b[k] - a[k]))
}

/// Some triangles of a part's surface together.
struct Patch {
    lo: V3,
    hi: V3,
    area: f64,
    /// What is seen of them along X, Y and Z, from both ends, m².
    seen: V3,
}

impl Patch {
    fn of<'a>(tris: impl Iterator<Item = &'a [V3; 3]>) -> Patch {
        let mut p = Patch { lo: [f64::INFINITY; 3], hi: [f64::NEG_INFINITY; 3], area: 0.0, seen: [0.0; 3] };
        for t in tris {
            let n = normal(t);
            p.area += fluidcraft_mesh::geom::norm(n);
            for a in 0..3 {
                p.seen[a] += n[a].abs();
                p.lo[a] = t.iter().map(|q| q[a]).fold(p.lo[a], f64::min);
                p.hi[a] = t.iter().map(|q| q[a]).fold(p.hi[a], f64::max);
            }
        }
        p
    }

    fn sides(&self) -> f64 {
        self.seen.iter().sum()
    }

    /// The faces that cells of the sizes `h` have on each m² that lies as it does.
    fn faces(&self, h: V3) -> f64 {
        (0..3).map(|a| self.seen[a] / (h[(a + 1) % 3] * h[(a + 2) % 3])).sum::<f64>() / self.sides().max(f64::MIN_POSITIVE)
    }
}

/// [`estimate_cells`] of a mesh inside the parts, whose fluid is `w`. Its small openings and narrow passages have most of the
/// cells: the finer ones they ask for reach past them, and over the walls beside them.
fn inside(p: &MeshPlan, w: &Within) -> usize {
    let base = p.base_size.value.max(1e-12);
    let root = w.cell(p.min, p.max, base);
    let buffer = fluidcraft_fv::sea_mesh::buffer_layers(p.growth.value) as f64;
    let own = |i: usize| halvings(base, p.surfaces.get(i).map_or(p.surface_size.value, |o| o.size));
    let sides = || p.parts.iter().enumerate().filter(|(i, _)| w.bounds_the_fluid(*i));
    // the triangles that ask for finer cells than the base size, those of a small opening too
    let mut asks = p.local_refinement();
    for (i, (_, tris)) in sides().filter(|(i, _)| own(*i) > 0) {
        let mut rest = vec![true; tris.len()];
        asks[i].iter().flat_map(|(_, which)| which).for_each(|&t| rest[t] = false);
        asks[i].push((base / 2f64.powi(own(i)), (0..tris.len()).filter(|&t| rest[t]).collect()));
    }
    let strips = Strips::of(p, root, &asks, buffer);
    // how much of a side asks for each size itself: all there is to go by where strips would be too many
    let asked = |i: usize, tris: &[[V3; 3]]| -> Vec<(i32, f64)> {
        let finer: Vec<(i32, f64)> = asks[i].iter().map(|(size, which)| (halvings(base, *size), which.iter().map(|&t| area(&tris[t])).sum())).collect();
        let rest = tris.iter().map(area).sum::<f64>() - finer.iter().map(|f| f.1).sum::<f64>();
        finer.into_iter().chain([(own(i), rest.max(0.0))]).collect()
    };
    let mut prisms = 0.0;
    for (i, (_, tris)) in sides().filter(|(i, _)| p.surfaces.get(*i).is_none_or(|o| o.layers)) {
        let side = Patch::of(tris.iter());
        let walls = match &strips {
            Some(s) => s.walls(tris, own(i)).into_iter().map(|(k, share)| (k.max(own(i)), share * side.area)).collect(),
            None => asked(i, tris),
        };
        let faces = |(k, area): (i32, f64)| WALL_FACES * area * side.faces(root.map(|r| r / 2f64.powi(k)));
        prisms += p.prism_layers.value as f64 * walls.into_iter().map(faces).sum::<f64>();
    }
    let closed = |sides: &[usize]| {
        let tris = sides.iter().filter_map(|&i| p.parts.get(i)).flat_map(|(_, tris)| tris.iter().copied()).collect();
        // (its sides are known to close it: rays along the plane do)
        SurfaceIndex::from_triangles(tris, Some([0.0, 0.0, 1.0]))
    };
    let (volumes, solids): (Vec<_>, Vec<_>) = (w.volumes.iter().map(|v| closed(v)).collect(), w.standing().iter().map(|s| closed(s)).collect());
    let fluid = |x: V3| volumes.iter().any(|v| v.inside(x)) && !solids.iter().any(|s| s.inside(x));
    // of the fluid what lies within `d` of `area` of its walls, in a round passage as wide as the mean
    let near: Vec<(i32, f64)> = if strips.is_some() { vec![] } else { sides().flat_map(|(i, (_, tris))| asked(i, tris)).collect() };
    let wide = 4.0 * w.volume / sides().flat_map(|(_, (_, tris))| tris).map(area).sum::<f64>().max(f64::MIN_POSITIVE);
    let along = |area: f64, d: f64| area * (d.min(0.5 * wide) - d.min(0.5 * wide).powi(2) / wide);
    let zones: Vec<(i32, f64)> = p.all_zones().map(|z| (halvings(base, z.size), z.volume())).collect();
    let cell = volume(root).max(f64::MIN_POSITIVE);
    let finest = near.iter().chain(&zones).map(|a| a.0).fold(strips.as_ref().map_or(0, |s| s.halved.len() as i32), i32::max);
    let (mut cells, mut finer) = (0.0, 0.0);
    for k in (1..=finest).rev() {
        let by_strips = strips.as_ref().map_or(0.0, |s| s.wet(k, fluid));
        let by_walls: f64 = near.iter().filter(|a| a.0 >= k).map(|&(n, area)| along(area, reach(base / 2f64.powi(n), n - k, buffer))).sum();
        let in_zones: f64 = zones.iter().filter(|z| z.0 >= k).map(|z| z.1).sum();
        let all = (by_strips + by_walls + in_zones).clamp(finer, w.volume.max(finer));
        cells += (all - finer) / cell * 8f64.powi(k);
        finer = all;
    }
    (cells + (w.volume - finer).max(0.0) / cell + prisms).round() as usize
}

/// About how many cells the automated mesh of `p` will have, without meshing: within a quarter on the
/// parts it was measured on, also where curvature refinement makes most of the cells.
pub fn estimate_cells(p: &MeshPlan) -> usize {
    if let Some(w) = &p.inside {
        return inside(p, w);
    }
    let base = p.base_size.value.max(1e-12);
    let grid = p.grid();
    let buffer = fluidcraft_fv::sea_mesh::buffer_layers(p.growth.value) as f64;
    // the advancing layer mesher lays even triangles of the size asked for, and cubes a little larger
    let own_wall = p.controls.mesher == fluidcraft::case::Mesher::AdvancingLayers;
    let longer = if own_wall { fluidcraft_mesh::advancing::longer(p.min, p.max, base) } else { 1.0 };
    // each part's surface has its own cell size, less what curves or lies close to another and gets finer cells
    let local = p.local_refinement();
    let strips = if own_wall { None } else { Strips::of(p, grid.cell_size(2.0 * base), &local, buffer) };
    let mut sources: Vec<Source> = vec![];
    let mut prisms = 0.0;
    for (i, ((_, tris), finer)) in p.parts.iter().zip(&local).enumerate() {
        let own = p.surfaces.get(i);
        let size = own.map_or(p.surface_size.value, |o| o.size);
        let part = Patch::of(tris.iter());
        if part.sides() <= 0.0 {
            continue;
        }
        let mut coarse = vec![true; tris.len()];
        finer.iter().flat_map(|(_, which)| which).for_each(|&t| coarse[t] = false);
        let mut patches = vec![(size, Patch::of(tris.iter().zip(coarse).filter(|(_, c)| *c).map(|(t, _)| t)))];
        // how much of the wall gets cells of each size
        let walls: Vec<(f64, f64)> = match &strips {
            Some(strips) => strips.walls(tris, halvings(base, size)).into_iter().map(|(k, share)| (if k == 0 { size } else { base / 2f64.powi(k) }, share * part.area)).collect(),
            None => {
                patches.extend(finer.iter().map(|(size, which)| (*size, Patch::of(which.iter().map(|&t| &tris[t])))));
                patches.iter().map(|(size, patch)| (*size, patch.area)).collect()
            }
        };
        if own.is_none_or(|o| o.layers) {
            // a point of an even mesh of triangles has 0.87 of a square cell to itself
            let faces = |(size, area): (f64, f64)| if own_wall { 1.15 * area / size.powi(2) } else { WALL_FACES * area * part.faces(grid.cell_size(size)) };
            prisms += p.prism_layers.value as f64 * walls.into_iter().map(faces).sum::<f64>();
        }
        for (size, patch) in patches.into_iter().map(|(size, patch)| (longer * size, patch)).filter(|(_, patch)| patch.area > 0.0) {
            // the surfaces of one size are one body, or stand close
            match sources.iter_mut().find(|s| s.size == size) {
                Some(s) => {
                    s.sides += patch.sides();
                    for a in 0..3 {
                        (s.lo[a], s.hi[a]) = (s.lo[a].min(patch.lo[a]), s.hi[a].max(patch.hi[a]));
                    }
                }
                None => sources.push(Source { size, lo: patch.lo, hi: patch.hi, inside: 0.0, sides: patch.sides() }),
            }
        }
    }
    sources.extend(p.wake_boxes().into_iter().map(|(lo, hi)| Source::filled(longer * p.wake_size.value, (lo, hi), volume([0, 1, 2].map(|a| hi[a] - lo[a])))));
    sources.extend(p.all_zones().map(|z| Source::filled(longer * z.size, z.bounds(), z.volume())));
    let whole = volume([0, 1, 2].map(|a| p.max[a] - p.min[a]));
    // from the finest size up, each takes what lies outside the sizes before it
    let (mut cubes, mut finer) = (0.0, 0.0);
    let finest = strips.as_ref().map_or(0, |s| s.halved.len() as i32);
    for k in (1..=sources.iter().map(|s| s.halvings(base)).fold(finest, i32::max)).rev() {
        let (mut regions, mut cells) = (vec![], 0.0);
        for s in sources.iter().filter(|s| s.halvings(base) >= k) {
            let m = s.halvings(base) - k;
            let r = s.within(p.min, p.max, m, buffer);
            cells += r.volume / volume(grid.cell_size(s.size * 2f64.powi(m)));
            regions.push(r);
        }
        if let Some(r) = strips.as_ref().and_then(|s| s.region(k)) {
            cells += r.volume / volume(grid.cell_size(base / 2f64.powi(k)));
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
    use std::collections::BTreeSet;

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
    fn points_lie_all_over_a_triangle_and_no_closer_than_asked_for() {
        let blunt = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.3, 0.8, 0.0]];
        // a sliver along a tube, 6 m long and 12 mm wide, whichever corner it begins with
        let sliver = [[0.0, 0.0, 0.0], [0.0, 0.012, 0.0], [0.0, 0.0, 6.0]];
        let turned = |t: [V3; 3], by: usize| [0, 1, 2].map(|k| t[(k + by) % 3]);
        for (t, step, most) in [(blunt, 0.05, 220), (sliver, 0.01, 1000), (turned(sliver, 1), 0.01, 1000), (turned(sliver, 2), 0.01, 1000), (blunt, 3.0, 1)] {
            let mut points = vec![];
            over(&t, step, |x| points.push(x));
            assert!(!points.is_empty() && points.len() <= most, "{} points", points.len());
            // any point of it has one of them close by
            for i in 0..=20 {
                for j in 0..=20 - i {
                    let x = [0, 1, 2].map(|a| t[0][a] + (t[1][a] - t[0][a]) * i as f64 / 20.0 + (t[2][a] - t[0][a]) * j as f64 / 20.0);
                    assert!(points.iter().any(|p| apart(*p, x) <= step), "{x:?} of {t:?}");
                }
            }
        }
        // a triangle without an area
        let mut points = vec![];
        over(&[[1.0; 3]; 3], 0.1, |x| points.push(x));
        assert_eq!(points, [[1.0; 3]]);
    }

    #[test]
    fn cells_grow_by_a_box_of_cells() {
        let cells: Vec<Cell> = (0..60).map(|i| [i * 7 % 11 - 3, i * 5 % 13, i * 3 % 17]).collect::<BTreeSet<_>>().into_iter().collect();
        for far in [0, 1, 2, 5, 6] {
            let box_of = |c: &Cell| {
                let c = *c;
                (-far..=far).flat_map(move |x| (-far..=far).flat_map(move |y| (-far..=far).map(move |z| [c[0] + x, c[1] + y, c[2] + z])))
            };
            let each: BTreeSet<Cell> = cells.iter().flat_map(box_of).collect();
            assert_eq!(grown(cells.clone(), far), each.into_iter().collect::<Vec<_>>(), "{far}");
        }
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
