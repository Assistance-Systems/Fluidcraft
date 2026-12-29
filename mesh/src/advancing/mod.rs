// SPDX-License-Identifier: AGPL-3.0-or-later
//! The advancing layer mesher: layers that grow out from an even mesh of the part's surface, and
//! polyhedra in the room that is left.
//!
//! The other meshers start with the cells of the space, cut or move them onto the part and make
//! room for the layers afterwards. A sharp edge then falls where the cells happen to be, and the
//! layers get what room there is. Here the order is the other way round, the one of the
//! "advancing layer mesher" of STAR-CCM+:
//!
//! 1. [`unite`] makes one surface of parts that run through each other, cut along each other by
//!    [`meet`], and [`surface`] lays even triangles on it, with its sharp edges as lines of mesh
//!    edges and its corners as mesh points. The triangles are smaller where walls stand close and
//!    where the surface bends within a cell.
//! 2. [`stack`]: every point moves out into the fluid, at an inward edge to where the faces that meet
//!    there cross when moved out. The layers lie between. Round an outward edge they go like a [`fan`],
//!    round a corner like a cap. Where there is less room they are lower, the one on the wall last.
//! 3. [`fill`]: the room outside is filled with tetrahedra that [`fit`] the outside of the layers
//!    exactly, as fine as the octree of the automated mesher asks for.
//! 4. [`cells`]: a polyhedron round every point of those, and under each of its wall faces a stack
//!    of prisms down to the part.
//! 5. The points of cells that lean are moved ([`crate::optimise`]), and corners that still have poor
//!    cells are built once more with a single way out.

pub mod cells;
pub mod delaunay;
pub mod fan;
pub mod fill;
pub mod fit;
pub mod meet;
pub mod stack;
pub mod surface;
pub mod unite;

use crate::layers::{Handoff, LayerReport};
use cells::Made;
use stack::Fronts;
use std::collections::{HashMap, HashSet};
use surface::SurfaceMesh;
use crate::octree::{bcc_lattice, OctreeSpec};
use crate::progress::{Progress, Stage};
use crate::{MeshError, PolyMesh, V3};

/// One surface of a part.
pub struct Skin {
    pub name: String,
    pub triangles: Vec<[V3; 3]>,
    /// The cell size on each triangle, m.
    pub sizes: Vec<f64>,
    /// Whether it gets the layers.
    pub layers: bool,
}

/// The layers asked for.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stack {
    pub layers: usize,
    /// Thickness of the layer on the wall, m.
    pub first: f64,
    /// Each layer this many times the one below it.
    pub ratio: f64,
}

impl Stack {
    pub fn total(&self) -> f64 {
        (0..self.layers).map(|k| self.first * self.ratio.powi(k as i32)).sum()
    }

    /// Where the layers of a stack `share` as high as asked for begin and end, as shares of its height.
    ///
    /// Where there is less room the layers grow more slowly, and the one on the wall keeps its
    /// thickness: how well the friction on the wall is found hangs on that one. With no room for so many
    /// even of that thickness, they are all as thick as each other.
    pub fn levels(&self, share: f64) -> Vec<f64> {
        let n = self.layers;
        let sums = |r: f64| (0..=n).scan((0.0, 1.0), |s, _| { let v = s.0; *s = (s.0 + s.1, s.1 * r); Some(v) }).collect::<Vec<f64>>();
        let want = share * self.total() / self.first;
        let (mut slow, mut fast) = if self.ratio > 1.0 { (1.0, self.ratio) } else { (self.ratio, self.ratio) };
        for _ in 0..50 {
            let r = 0.5 * (slow + fast);
            if sums(r)[n] < want { slow = r } else { fast = r }
        }
        let at = sums(fast);
        at.iter().map(|v| v / at[n]).collect()
    }
}

/// The most points of the surface mesh.
const MOST_SURFACE_POINTS: usize = 2_000_000;

/// Faces further than this off orthogonal have the points round them moved, degrees.
const LIMIT: f64 = 60.0;
/// Further than this off, the layers beside a face give way too, whether they are whole or not.
const POOR: f64 = 69.5;
const SWEEPS: usize = 20;
/// How often cells are moved as wholes and then their points again.
const TURNS: usize = 4;
/// A face further than this off has the fans beside it taken away, degrees, and how many times.
const FOLDED: f64 = 80.0;
const AGAIN: usize = 2;

/// Mesh the room round `skins`. `spec` gives the domain and the sizes in it, its surfaces standing
/// for how fine the cells near the parts are.
pub fn generate(skins: &[Skin], spec: &OctreeSpec, stack: &Stack, progress: &Progress) -> Result<(PolyMesh, LayerReport), MeshError> {
    let (lo, hi) = (spec.min, spec.max);
    let mut soup = unite::Soup::default();
    for (i, s) in skins.iter().enumerate() {
        soup.tris.extend(&s.triangles);
        soup.from.extend(s.sizes.iter().map(|&h| (i as u32, h)));
    }
    let mut soup = unite::without_strips(unite::unite(soup));
    unite::stand(&mut soup, lo, hi);
    let reference = surface::Reference::new(&soup, lo, hi)?;
    let m = surface::remesh(&reference, MOST_SURFACE_POINTS, progress)?;
    surface::check(&m, &reference)?;
    let n = if skins.iter().any(|s| s.layers) { stack.layers } else { 0 };
    let total = if n > 0 { stack.total() } else { 0.0 };
    let patch = |region: u32| reference.patch[region as usize];
    let fronts = stack::aim(&m, lo, hi, |r| n > 0 && skins[patch(r) as usize].layers);
    let lattice = bcc_lattice(&even(spec), progress)?;
    let names: Vec<String> = skins.iter().map(|s| s.name.clone()).collect();
    let one_way = (m, fronts);
    // all from the fans on, with the points `barred` going without
    let build = |barred: &mut HashSet<u32>| -> Result<(SurfaceMesh, Fronts, Made), MeshError> {
        let (mut m, mut fronts) = one_way.clone();
        if n > 0 {
            // no fan where the layers would run through each other however thin they are
            for _ in 0..8 {
                (m, fronts) = one_way.clone();
                fan::open(&mut m, &mut fronts, lo, hi, total, patch, barred);
                let tangled = stack::tangled(&m, &fronts);
                let before = barred.len();
                barred.extend(tangled.into_iter().filter(|&p| (p as usize) < one_way.0.x.len()));
                if barred.len() == before {
                    break;
                }
            }
            stack::grow(&m, &mut fronts, lo, hi, total);
        }
        let last = |share: f64| if share > 0.0 { total * share * (1.0 - stack.levels(share)[n - 1]) } else { 0.0 };
        let core = fill::fill(&mut m, &mut fronts, last, &lattice, lo, hi, progress)?;
        progress.at(Stage::Layers, 0.0);
        let mut made = cells::cells(&m, &fronts, &core, if n > 0 { Some(stack) } else { None }, &names, &reference, lo, hi)?;
        for (from, held) in [(LIMIT, &made.held), (POOR, &made.base)] {
            let (smooth, _) = crate::optimise::improve_in_box(&made.mesh, LIMIT, from, false, SWEEPS, held, (lo, hi));
            progress.check()?;
            made.mesh = smooth;
        }
        // what is left goes by whole cells and by points in turn
        for _ in 0..TURNS {
            let (moved, moves) = crate::optimise::shift_in_box(&made.mesh, LIMIT, POOR, SWEEPS / 4, &made.base, (lo, hi));
            if moves == 0 {
                break;
            }
            let (smooth, _) = crate::optimise::improve_in_box(&moved, LIMIT, POOR, false, SWEEPS, &made.base, (lo, hi));
            progress.check()?;
            made.mesh = smooth;
        }
        Ok((m, fronts, made))
    };
    let mut barred = HashSet::new();
    let (mut m, mut fronts, mut made) = build(&mut barred)?;
    // where that gave poor cells at an edge or a corner, once more without a fan there
    let mut poor = folded(&made.mesh);
    for _ in 0..if n > 0 { AGAIN } else { 0 } {
        let before = barred.len();
        barred.extend(beside(&one_way.0, &m, &poor));
        if barred.len() == before {
            break;
        }
        let other = match build(&mut barred) {
            Ok(other) => other,
            Err(MeshError::Cancelled) => return Err(MeshError::Cancelled),
            Err(_) => break,
        };
        let left = folded(&other.2.mesh);
        let sum = |f: &[(V3, f64)]| f.iter().map(|f| f.1).sum::<f64>();
        if sum(&left) < sum(&poor) {
            (m, fronts, made) = other;
            poor = left;
        }
    }
    // skewed faces last: the core gives way first, then all layers but the one on the wall
    for held in [&made.held, &made.low] {
        made.mesh = crate::optimise::improve_in_box(&made.mesh, LIMIT, POOR, true, SWEEPS, held, (lo, hi)).0;
        progress.check()?;
    }
    lower(&mut made, (lo, hi));
    // no flow runs on a cell that is inside out
    let inside_out = made.mesh.cell_volumes().iter().filter(|&&v| v <= 0.0).count();
    if inside_out > 0 {
        return Err(MeshError::Topology(format!("{inside_out} cells would be inside out")));
    }
    // on a surface with layers
    let layered = |t: u32| skins[patch(m.region[t as usize]) as usize].layers;
    let used: Vec<f64> = (0..m.x.len()).filter(|&p| !m.of[p].is_empty() && m.of[p].iter().all(|&t| layered(t))).map(|p| fronts.share[p]).collect();
    let thin = m.live().filter(|&t| layered(t) && m.tris[t as usize].iter().map(|&p| fronts.share[p as usize]).sum::<f64>() < 1.5).count();
    let above = handoff(&made);
    let report = if n == 0 {
        LayerReport::default()
    } else {
        LayerReport {
            layers: n,
            prism_cells: made.prisms,
            thickness: total,
            thinned_points: used.iter().filter(|&&s| s < 1.0 - 1e-9).count(),
            min_share: used.iter().copied().fold(1.0, f64::min),
            // two triangles of the front to each wall face
            thin_faces: thin / 2,
            min_last_to_cell: above.map_or(0.0, |a| a.min_ratio),
            handoff: above,
            ..Default::default()
        }
    };
    Ok((made.mesh, report))
}

/// The least a last layer should be of the cell above it.
const STEP: f64 = 0.2;

/// Where a stack of layers meets the core: the core cell, the face between them, the wall face, and how
/// high the last layer and the core cell are.
struct Top {
    core: usize,
    face: usize,
    wall: usize,
    last: f64,
    above: f64,
}

fn tops(made: &Made) -> Vec<Top> {
    use crate::geom::{dot, norm, scale, sub};
    let m = &made.mesh;
    let centre = m.face_centres();
    let of = |&[core, last, first]: &[usize; 3]| {
        let face = m.cell_faces(last).iter().copied().find(|&f| f < m.n_internal_faces() && (m.owner()[f] == core || m.neighbour()[f] == core))?;
        let wall = m.cell_faces(first).iter().copied().find(|&f| f >= m.n_internal_faces())?;
        let n = scale(m.face_areas()[face], 1.0 / norm(m.face_areas()[face]));
        // both by where the cell has its middle
        let high = |c: usize| 2.0 * dot(n, sub(centre[face], m.cell_centres()[c])).abs();
        Some(Top { core, face, wall, last: high(last), above: high(core) })
    };
    made.stacks.iter().filter_map(of).collect()
}

/// How thick the last layer is for the core cell above it, on every wall face.
fn handoff(made: &Made) -> Option<Handoff> {
    let tops = tops(made);
    let worst = tops.iter().min_by(|a, b| (a.last / a.above).total_cmp(&(b.last / b.above)))?;
    Some(Handoff {
        columns: tops.len(),
        below_target: tops.iter().filter(|t| t.last < STEP * t.above).count(),
        min_ratio: worst.last / worst.above,
        worst_wall: worst.wall,
        last_height: worst.last,
        core_height: worst.above,
    })
}

/// Bring core cells down that are still too high for the last layer under them.
fn lower(made: &mut Made, sides: (V3, V3)) {
    let tall: Vec<(usize, usize, f64)> = tops(made).iter().filter(|t| t.last < STEP * t.above).map(|t| (t.core, t.face, 0.97 * t.last / STEP / t.above)).collect();
    if tall.is_empty() {
        return;
    }
    let mut held: Vec<usize> = made.stacks.iter().flat_map(|s| made.mesh.cell_points(s[1])).collect();
    held.extend(&made.held);
    held.extend(&made.base);
    made.mesh = crate::optimise::lower_in_box(&made.mesh, &tall, &held, sides);
}

/// The middles of the faces far off orthogonal, each with how poor it is.
fn folded(mesh: &PolyMesh) -> Vec<(V3, f64)> {
    use crate::geom::{dot, norm, sub};
    let (area, middle, centre, own) = (mesh.face_areas(), mesh.face_centres(), mesh.cell_centres(), mesh.owner());
    mesh.neighbour()
        .iter()
        .enumerate()
        .filter_map(|(f, &n)| {
            let d = sub(centre[n], centre[own[f]]);
            let off = (dot(d, area[f]) / (norm(d) * norm(area[f]))).clamp(-1.0, 1.0).acos().to_degrees();
            (off > FOLDED).then(|| (middle[f], ((off - POOR) / 10.0).powi(2)))
        })
        .collect()
}

/// The points of the lines of `m` that are next to the places `poor` and have a fan in `fanned`.
fn beside(m: &SurfaceMesh, fanned: &SurfaceMesh, poor: &[(V3, f64)]) -> Vec<u32> {
    use crate::geom::{norm, sub};
    let place = |x: V3| x.map(f64::to_bits);
    let mut ways: HashMap<[u64; 3], usize> = HashMap::new();
    for p in (0..fanned.x.len()).filter(|&p| !fanned.of[p].is_empty()) {
        *ways.entry(place(fanned.x[p])).or_default() += 1;
    }
    let mut on: Vec<u32> = m.lines.keys().flat_map(|e| [e.0, e.1]).collect();
    on.sort_unstable();
    on.dedup();
    on.retain(|&p| { let p = p as usize; ways.get(&place(m.x[p])).is_some_and(|&n| n > 1) && poor.iter().any(|f| norm(sub(f.0, m.x[p])) < m.h[p]) });
    on
}

/// How many times the sizes asked for the cells of the core get, in a domain from `min` to `max` with root
/// cells of about `base`.
pub fn longer(min: V3, max: V3, base: f64) -> f64 {
    let longest = (0..3).map(|a| { let n = (max[a] - min[a]) / base; n / n.round().max(1.0) }).fold(1.0, f64::max);
    if longest < 1.3 { longest * (1.0 + 1e-9) } else { 1.0 }
}

/// `spec` with its sizes a little larger where the domain is no whole number of base sizes long: the
/// octree halves its cells along each axis by itself until they are no larger than asked, and a root
/// cell a hundredth too long along one axis would make cells half as long along that one.
fn even(spec: &OctreeSpec) -> OctreeSpec {
    let mut s = spec.clone();
    let k = longer(spec.min, spec.max, spec.base_size);
    if k > 1.0 {
        s.surfaces.iter_mut().filter_map(|x| x.size.as_mut()).for_each(|h| *h *= k);
        s.boxes.iter_mut().for_each(|x| x.size *= k);
        s.spheres.iter_mut().for_each(|x| x.size *= k);
        s.cylinders.iter_mut().for_each(|x| x.size *= k);
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_layer_on_the_wall_keeps_its_thickness_where_there_is_less_room() {
        let s = Stack { layers: 8, first: 1e-3, ratio: 1.3 };
        let heights = |share: f64| s.levels(share).iter().map(|v| v * share * s.total()).collect::<Vec<f64>>();
        let whole = heights(1.0);
        assert_eq!(whole.len(), 9);
        assert!((0..9).all(|k| (whole[k] - 1e-3 * (1.3f64.powi(k as i32) - 1.0) / 0.3).abs() < 1e-12), "{whole:?}");
        // eight layers of the first one's thickness take a third of the whole height
        for share in [0.9, 0.6, 0.35] {
            let h = heights(share);
            assert!((h[1] - 1e-3).abs() < 1e-9 && (h[8] - share * s.total()).abs() < 1e-12, "{share}: {h:?}");
            assert!(h.windows(3).all(|w| (1.0..1.3).contains(&((w[2] - w[1]) / (w[1] - w[0])))), "{share}: {h:?}");
        }
        let h = heights(0.1);
        assert!(h.windows(2).all(|w| (w[1] - w[0] - 0.1 * s.total() / 8.0).abs() < 1e-9), "{h:?}");
    }

    #[test]
    fn layers_that_get_thinner_outwards_are_spread_the_same_way() {
        let s = Stack { layers: 4, first: 1e-3, ratio: 0.8 };
        let l = s.levels(0.5);
        assert!((l[1] * s.total() - 1e-3).abs() < 1e-12 && l[4] == 1.0, "{l:?}");
    }
}
