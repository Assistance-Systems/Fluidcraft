//! Hex-dominant octree mesher: the castellated stage.
//!
//! The domain box is split into a regular grid of root cells of about the base size. Cells are
//! then halved, independently along each axis, until they meet the sizes asked for near the
//! surfaces, inside refinement boxes, balls and cylinders and in the free-surface band. Every size grows outwards
//! from where it is asked for: `buffer_layers` cells of each size come before the next doubling,
//! and neighbouring cells differ by at most one level along each axis (2:1 balance). Cells whose
//! centre lies inside a closed body are removed, which leaves a stair-stepped ("castellated")
//! body surface. Snapping that surface onto the geometry and adding prism layers are later steps.
//!
//! All cells are axis-aligned boxes on an integer lattice, so the mesh is exact: a face between a
//! large and two small cells is split into two faces, and the corners of the small cells become
//! extra (hanging) points on the large cell's edges. The solver sees these cells as polyhedra.
//!
//! **Free-surface band.** For water entry and waves the water surface must be resolved
//! everywhere it can move. [`FreeSurfaceBand`] asks for a vertical size `dz` and a horizontal
//! size `dx` within `z ± half_thickness`; above and below the band the cells coarsen in steps,
//! keeping `buffer_layers` cells of each size. The band cells are plain boxes of one size, with
//! no snapping or smoothing, which is what a sharp interface scheme wants. [`band_warnings`]
//! is the preflight check for a band that is too thin or irregular.
//!
//! Boundary patches: the six domain sides are `domain/x-`, `domain/x+`, … (in 2D the z sides
//! form one `frontAndBack` patch of kind `Empty`), and the body faces take the name of the
//! nearest surface.
//!
//! **Flow inside a part.** With [`OctreeSpec::volumes`] the mesh fills closed volumes (the hollow
//! of a pipe with a lid on each opening) instead of the box around the bodies. The box then only
//! holds the lattice, and no patch is made of its sides: every boundary face takes the name of the
//! surface that the line from its cell to the removed cell behind it crosses, so an inlet's disc
//! and the pipe's wall meet along the disc's rim.

#![allow(clippy::needless_range_loop)]

mod diagonal;
mod level;
mod thin;
pub use diagonal::generate_diagonal;

use crate::build::PatchSpec;
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::progress::{Progress, Stage};
use crate::search::{Aabb, Bvh, SurfaceIndex};
use crate::{build, MeshError, PatchKind, PolyMesh, V3};
use std::collections::{HashMap, HashSet};

/// Finest level along an axis: a root cell can be halved this many times.
const L: u32 = 20;

/// A triangulated surface (an STL solid, a CAD body).
#[derive(Clone, Debug)]
pub struct Surface {
    /// Patch name for the body faces cut out along this surface.
    pub name: String,
    pub triangles: Vec<[V3; 3]>,
    /// Cell size wanted on the surface; `None` leaves the surface unrefined.
    pub size: Option<f64>,
    /// Remove the cells inside (a solid body). False for a surface used only for refinement.
    pub remove_inside: bool,
}

/// Refine everything inside an axis-aligned box to `size`.
#[derive(Clone, Debug)]
pub struct RefinementBox {
    pub min: V3,
    pub max: V3,
    pub size: f64,
}

/// Refine everything within `radius` of `centre` to `size` (cubic cells), for example where a
/// body crosses the free surface, where splash makes the surface steep in every direction.
#[derive(Clone, Debug)]
pub struct RefinementSphere {
    pub centre: V3,
    pub radius: f64,
    pub size: f64,
}

/// Refine everything inside a cylinder to `size` (cubic cells): a disk or a tube around an axis,
/// such as a propeller's or a rotor's zone or a jet. Cells are refined by their distance to the
/// cylinder itself, not to its bounding box, so a long tilted cylinder gets no more cells than
/// it needs.
#[derive(Clone, Debug)]
pub struct RefinementCylinder {
    /// The middle of its axis.
    pub centre: V3,
    /// The direction of its axis (any length but zero).
    pub axis: V3,
    pub radius: f64,
    /// Its whole length along the axis, half on each side of the centre.
    pub length: f64,
    pub size: f64,
}

impl RefinementCylinder {
    /// The axis as a unit vector (+X for a zero one).
    fn unit_axis(&self) -> V3 {
        let n = norm(self.axis);
        if n > 0.0 && n.is_finite() {
            scale(self.axis, 1.0 / n)
        } else {
            [1.0, 0.0, 0.0]
        }
    }

    /// The distance from point `p` to the cylinder: 0 inside it (the point-in-cylinder test).
    pub fn distance(&self, p: V3) -> f64 {
        let a = self.unit_axis();
        let d = sub(p, self.centre);
        let along = dot(d, a);
        let radial = (dot(d, d) - along * along).max(0.0).sqrt();
        let (x, r) = ((along.abs() - 0.5 * self.length).max(0.0), (radial - self.radius).max(0.0));
        (x * x + r * r).sqrt()
    }

    /// The cylinder's bounding box.
    pub fn bounds(&self) -> (V3, V3) {
        let a = self.unit_axis();
        let h: V3 = [0, 1, 2].map(|k| 0.5 * self.length * a[k].abs() + self.radius * (1.0 - a[k] * a[k]).max(0.0).sqrt());
        (sub(self.centre, h), add(self.centre, h))
    }

    /// A lower bound of the distance from the box `lo`..`hi` to the cylinder, exact to within
    /// half the box's diagonal: the distance from its centre less that, or the gap to the
    /// cylinder's bounding box when that is more.
    fn gap(&self, lo: V3, hi: V3) -> f64 {
        let mid = scale(add(lo, hi), 0.5);
        let by_centre = self.distance(mid) - 0.5 * norm(sub(hi, lo));
        let (blo, bhi) = self.bounds();
        let by_box = (0..3).map(|a| gap(lo[a], hi[a], blo[a], bhi[a])).fold(0.0, f64::max);
        by_centre.max(by_box).max(0.0)
    }
}

/// Refine everything inside a box turned about the vertical to `size` (cubic cells): a row of trees
/// along a street that runs at a slant. Cells are refined by their distance to the turned box
/// itself, not to its bounding box, as for a [`RefinementCylinder`].
#[derive(Clone, Debug)]
pub struct RefinementTurnedBox {
    pub centre: V3,
    /// Its length, width and height, m.
    pub extent: V3,
    /// How far its length is turned from x towards y, degrees.
    pub turn: f64,
    pub size: f64,
}

impl RefinementTurnedBox {
    /// A lower bound of the distance from the box `lo`..`hi` to the turned one: the widest gap
    /// between the two seen along the axes and along the turned box's own sides. It is zero only
    /// where they meet.
    fn gap(&self, lo: V3, hi: V3) -> f64 {
        let (s, c) = self.turn.to_radians().sin_cos();
        let (u, v): (V3, V3) = ([c, s, 0.0], [-s, c, 0.0]);
        let half = |e: V3| 0.5 * (self.extent[0] * dot(u, e).abs() + self.extent[1] * dot(v, e).abs() + self.extent[2] * e[2].abs());
        let (mid, side) = (scale(add(lo, hi), 0.5), sub(hi, lo));
        [u, v, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
            .into_iter()
            .map(|e| {
                let reach = 0.5 * (0..3).map(|a| side[a] * e[a].abs()).sum::<f64>();
                dot(sub(mid, self.centre), e).abs() - half(e) - reach
            })
            .fold(0.0, f64::max)
    }
}

/// A layer of regular cells around the still water level, coarsening above and below.
#[derive(Clone, Debug)]
pub struct FreeSurfaceBand {
    /// Height of the still water surface.
    pub z: f64,
    /// The band is `z − half_thickness … z + half_thickness`. With waves it must cover the
    /// crests and troughs with room to spare.
    pub half_thickness: f64,
    /// Vertical cell size in the band.
    pub dz: f64,
    /// Horizontal cell size in the band.
    pub dx: f64,
    /// Horizontal extent `[xmin, ymin, xmax, ymax]`; `None` is the whole domain. Outside it the
    /// cells also coarsen horizontally.
    pub horizontal: Option<[f64; 4]>,
    /// Wave height (crest to trough), 0 for calm water. Only used by [`band_warnings`].
    pub wave_height: f64,
}

#[derive(Clone, Debug)]
pub struct OctreeSpec {
    pub min: V3,
    pub max: V3,
    /// Root cell size. Root cells are as close to it as the domain allows.
    pub base_size: f64,
    /// Root cells along each axis, instead of as many of `base_size` as come nearest.
    pub root: Option<[usize; 3]>,
    pub surfaces: Vec<Surface>,
    pub boxes: Vec<RefinementBox>,
    pub spheres: Vec<RefinementSphere>,
    pub cylinders: Vec<RefinementCylinder>,
    pub turned_boxes: Vec<RefinementTurnedBox>,
    pub band: Option<FreeSurfaceBand>,
    /// Outside the band's horizontal extent, coarsen the band only horizontally: the cells keep
    /// the band's vertical size (flat cells, fine in z and coarse in x and y) all the way to the
    /// domain sides, so the water surface stays resolved over the whole tank at a small cost.
    /// `false` coarsens in all directions alike.
    pub band_flat_outside: bool,
    /// Cells of each size before the size doubles (at least 1).
    pub buffer_layers: usize,
    /// One cell layer between z = min and z = max, never refined in z.
    pub two_d: bool,
    /// Stop with an error above this many cubes of the octree (the cells of the trimmed mesh).
    pub max_cells: usize,
    /// How many cells of the mesh made a cube of the octree comes to, about: 1 for the trimmed
    /// mesh, more for the meshers that cut the cubes up. Only the words of the "too many cells"
    /// error and the progress of refining use it, which speak of cells of the mesh.
    pub cells_per_cube: f64,
    /// Surfaces (indices into `surfaces`) that close one solid only together: a part split
    /// into named faces, each its own patch. A body surface in no group closes a solid alone.
    pub joined: Vec<Vec<usize>>,
    /// The volumes the mesh fills, each the surfaces (indices into `surfaces`) that close it
    /// together: the walls of a pipe and the lids on its openings. Cells inside any of them are
    /// kept, less those inside a solid (a surface with `remove_inside`). Empty: the whole box less
    /// the solids, the flow around the parts.
    pub volumes: Vec<Vec<usize>>,
    /// Surfaces (indices into `surfaces`) that the flow crosses, such as the lids on a pipe's
    /// openings: their patches are not walls. Of the volumes' cells only those joined to one of
    /// these are kept, so a pocket that no flow reaches (a passage narrower than a cell cut it
    /// off) is not left as a region without a pressure of its own. Used with `volumes`.
    pub open: Vec<usize>,
    /// The largest cell inside the volumes. The root cells can then be larger than any cell of
    /// the mesh, and the space around a long bent pipe takes few of them.
    pub fill: Option<f64>,
}

/// The most cells an octree mesh may have: above it meshing stops with an error.
pub const MAX_CELLS: usize = 20_000_000;

impl OctreeSpec {
    pub fn new(min: V3, max: V3, base_size: f64) -> OctreeSpec {
        OctreeSpec {
            min,
            max,
            base_size,
            root: None,
            surfaces: vec![],
            boxes: vec![],
            spheres: vec![],
            cylinders: vec![],
            turned_boxes: vec![],
            band: None,
            band_flat_outside: false,
            buffer_layers: 3,
            two_d: false,
            max_cells: MAX_CELLS,
            cells_per_cube: 1.0,
            joined: vec![],
            volumes: vec![],
            open: vec![],
            fill: None,
        }
    }

    /// The sizes along X, Y and Z of the cells made where cells of at most `h` are asked for: the
    /// root cells, which fit the box a whole number of times along each axis, halved along each
    /// until they are at most `h`. Root cells a little larger than the base size are halved once
    /// more than the base size itself would be.
    pub fn cell_size(&self, h: f64) -> V3 {
        let grid = Lattice::new(self);
        [0, 1, 2].map(|a| grid.size_for(a, h))
    }

    /// A free-fall water-entry setup for a body (a lifeboat): a domain of about 100 m across
    /// for a 10 m body (150 m with waves), at least ten body lengths either way, reaching half
    /// as deep below the water and a quarter above the body; a regular band around the water
    /// surface; and the body refined to `body_length / 100`.
    pub fn water_entry(body: Surface, water_z: f64, wave_height: f64) -> OctreeSpec {
        let b = Aabb::of_points(body.triangles.iter().flatten());
        let len: f64 = (0..3).map(|a| b.hi[a] - b.lo[a]).fold(0.0, f64::max);
        let across = if wave_height > 0.0 { 15.0 * len } else { 10.0 * len };
        let c = b.centre();
        let base = across / 32.0;
        let min = [c[0] - across / 2.0, c[1] - across / 2.0, water_z - across / 2.0];
        let max = [
            c[0] + across / 2.0,
            c[1] + across / 2.0,
            (b.hi[2] + 0.25 * across).max(water_z + across / 4.0),
        ];
        let dz = len / 50.0;
        let band = FreeSurfaceBand {
            z: water_z,
            half_thickness: (wave_height / 2.0 + 4.0 * dz).max(0.05 * len),
            dz,
            dx: 4.0 * dz,
            horizontal: None,
            wave_height,
        };
        let body = Surface {
            size: body.size.or(Some(len / 100.0)),
            remove_inside: true,
            ..body
        };
        OctreeSpec {
            surfaces: vec![body],
            band: Some(band),
            ..OctreeSpec::new(min, max, base)
        }
    }
}

/// The triangles of each solid whose inside is removed: a body surface alone, or the
/// surfaces of a joined group together.
pub(crate) fn solid_triangles(spec: &OctreeSpec) -> Vec<Vec<[V3; 3]>> {
    let group_of = |i: usize| spec.joined.iter().position(|g| g.contains(&i));
    let mut out = vec![];
    let mut done = vec![false; spec.joined.len()];
    for (i, s) in spec.surfaces.iter().enumerate().filter(|(_, s)| s.remove_inside) {
        match group_of(i) {
            Some(g) if done[g] => {}
            Some(g) => {
                done[g] = true;
                let tris = spec.joined[g]
                    .iter()
                    .filter_map(|&k| spec.surfaces.get(k))
                    .filter(|s| s.remove_inside)
                    .flat_map(|s| s.triangles.iter().copied())
                    .collect();
                out.push(tris);
            }
            None => out.push(s.triangles.clone()),
        }
    }
    out
}

/// The volumes the mesh fills, each as the closed surface around it, wound outwards however its
/// surfaces are.
fn filled(spec: &OctreeSpec) -> Vec<SurfaceIndex> {
    let plane = spec.two_d.then_some([0.0, 0.0, 1.0]);
    let around = |g: &Vec<usize>| {
        let mut tris: Vec<[V3; 3]> = g.iter().filter_map(|&k| spec.surfaces.get(k)).flat_map(|s| s.triangles.iter().copied()).collect();
        if tris.iter().map(|t| dot(t[0], cross(t[1], t[2]))).sum::<f64>() < 0.0 {
            tris.iter_mut().for_each(|t| t.swap(1, 2));
        }
        SurfaceIndex::from_triangles(tris, plane)
    };
    spec.volumes.iter().map(around).collect()
}

/// What was made.
#[derive(Debug)]
pub struct OctreeMesh {
    pub mesh: PolyMesh,
    /// Number of cells of each size, as (cell size [dx, dy, dz], count), finest first.
    pub sizes: Vec<(V3, usize)>,
    pub warnings: Vec<String>,
}

/// Preflight check of the free-surface band. Each warning says what to change.
pub fn band_warnings(spec: &OctreeSpec) -> Vec<String> {
    let mut w = Vec::new();
    let Some(b) = &spec.band else { return w };
    if b.dz <= 0.0 || b.dx <= 0.0 || b.half_thickness <= 0.0 {
        w.push("The free-surface band needs positive sizes and thickness.".into());
        return w;
    }
    let lattice = Lattice::new(spec);
    let dz = lattice.size_for(2, b.dz);
    let dx = lattice.size_for(0, b.dx).max(lattice.size_for(1, b.dx));
    let n = 2.0 * b.half_thickness / dz;
    if n < 8.0 {
        w.push(format!(
            "The free-surface band is only {n:.0} cells thick (cells of {dz:.3} m in {:.3} m). Make it at least 8 cells \
             thick, so the water surface stays inside cells of one size as it moves.",
            2.0 * b.half_thickness
        ));
    }
    if b.wave_height > 0.0 && b.half_thickness < b.wave_height / 2.0 + 2.0 * dz {
        w.push(format!(
            "The free-surface band (±{:.2} m) does not cover the waves ({:.2} m crest to trough) with two cells to spare. \
             Make the half thickness at least {:.2} m.",
            b.half_thickness,
            b.wave_height,
            b.wave_height / 2.0 + 2.0 * dz
        ));
    }
    if dx / dz > 16.0 {
        w.push(format!(
            "The cells in the free-surface band are {:.0} times wider than high, which smears the surface where it tilts. \
             Keep the horizontal size below 16 × the vertical size ({:.3} m).",
            dx / dz,
            16.0 * dz
        ));
    }
    if (b.z - b.half_thickness) < spec.min[2] || (b.z + b.half_thickness) > spec.max[2] {
        w.push("The free-surface band reaches outside the domain; move the water level or enlarge the domain.".into());
    }
    for s in &spec.surfaces {
        if let Some(h) = s.size {
            let bb = Aabb::of_points(s.triangles.iter().flatten());
            let crosses = bb.lo[2] < b.z + b.half_thickness && bb.hi[2] > b.z - b.half_thickness;
            if crosses && h > dz * 1.01 && h < dx * 0.99 {
                w.push(format!(
                    "Near {} the band cells are refined to {h:.3} m, between the band's vertical ({dz:.3} m) and horizontal \
                     ({dx:.3} m) sizes, so the band is irregular there. Use a surface size of at most {dz:.3} m.",
                    s.name
                ));
            }
        }
    }
    if !spec.surfaces.is_empty() {
        let mut bb = Aabb::of_points(spec.surfaces[0].triangles.iter().flatten());
        for s in &spec.surfaces[1..] {
            bb = bb.union(&Aabb::of_points(s.triangles.iter().flatten()));
        }
        let len = (0..2).map(|a| bb.hi[a] - bb.lo[a]).fold(0.0, f64::max);
        let across = (0..2).map(|a| spec.max[a] - spec.min[a]).fold(f64::INFINITY, f64::min);
        let want = if b.wave_height > 0.0 { 15.0 } else { 10.0 };
        if len > 0.0 && across < want * len {
            w.push(format!(
                "The domain is {across:.0} m across, {:.1} body lengths. For water entry use about {want:.0} body lengths \
                 ({:.0} m), so reflections from the sides stay away from the body.",
                across / len,
                want * len
            ));
        }
    }
    w
}

/// The integer lattice: root grid and the finest spacing per axis.
struct Lattice {
    min: V3,
    n0: [u64; 3],
    h0: V3,
    max_level: [u8; 3],
}

impl Lattice {
    fn new(spec: &OctreeSpec) -> Lattice {
        let mut n0 = [1u64; 3];
        let mut h0 = [0.0; 3];
        for a in 0..3 {
            let len = spec.max[a] - spec.min[a];
            if !(spec.two_d && a == 2) {
                n0[a] = spec.root.map_or((len / spec.base_size).round() as u64, |n| n[a] as u64).max(1);
            }
            h0[a] = len / n0[a] as f64;
        }
        let max_level = if spec.two_d {
            [L as u8, L as u8, 0]
        } else {
            [L as u8; 3]
        };
        Lattice {
            min: spec.min,
            n0,
            h0,
            max_level,
        }
    }
    fn end(&self, a: usize) -> u64 {
        self.n0[a] << L
    }
    fn coord(&self, a: usize, x: u64) -> f64 {
        self.min[a] + self.h0[a] * (x as f64) / ((1u64 << L) as f64)
    }
    /// The lattice size (root size halved) at or just below `h` along axis `a`.
    fn size_for(&self, a: usize, h: f64) -> f64 {
        let mut s = self.h0[a];
        let mut l = 0;
        while s > h * (1.0 + 1e-9) && l < self.max_level[a] {
            s /= 2.0;
            l += 1;
        }
        s
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Leaf {
    l: [u8; 3],
    i: [u64; 3],
}

impl Leaf {
    fn span(&self, a: usize) -> u64 {
        1u64 << (L - self.l[a] as u32)
    }
    fn lo(&self, a: usize) -> u64 {
        self.i[a] * self.span(a)
    }
    fn hi(&self, a: usize) -> u64 {
        (self.i[a] + 1) * self.span(a)
    }
    /// Children after halving along the axes marked in `axes`.
    fn split(&self, axes: [bool; 3]) -> Vec<Leaf> {
        let mut out = vec![*self];
        for a in 0..3 {
            if axes[a] {
                out = out
                    .into_iter()
                    .flat_map(|c| {
                        (0..2).map(move |k| {
                            let mut d = c;
                            d.l[a] += 1;
                            d.i[a] = 2 * c.i[a] + k;
                            d
                        })
                    })
                    .collect();
            }
        }
        out
    }
}

/// The set of leaves, with point location on the lattice.
struct Tree {
    leaves: HashSet<Leaf>,
    levels: HashSet<[u8; 3]>,
}

impl Tree {
    fn insert(&mut self, c: Leaf) {
        self.levels.insert(c.l);
        self.leaves.insert(c);
    }
    /// The leaf whose half-open box contains lattice point `x`.
    fn locate(&self, x: [u64; 3]) -> Option<Leaf> {
        for l in &self.levels {
            let c = Leaf {
                l: *l,
                i: [0, 1, 2].map(|a| x[a] >> (L - l[a] as u32)),
            };
            if self.leaves.contains(&c) {
                return Some(c);
            }
        }
        None
    }
    /// The leaves across side (`axis`, `plus`) of `c`, each with the shared rectangle
    /// `[b0, b1, c0, c1]` in the two other axes (`(axis+1)%3`, `(axis+2)%3`). Empty at the
    /// domain boundary.
    fn across(&self, lat: &Lattice, c: &Leaf, axis: usize, plus: bool) -> Vec<(Leaf, [u64; 4])> {
        let (b, cc) = ((axis + 1) % 3, (axis + 2) % 3);
        let probe = if plus {
            if c.hi(axis) == lat.end(axis) {
                return vec![];
            }
            c.hi(axis)
        } else {
            if c.lo(axis) == 0 {
                return vec![];
            }
            c.lo(axis) - 1
        };
        let mut out = Vec::new();
        let mut stack = vec![[c.lo(b), c.hi(b), c.lo(cc), c.hi(cc)]];
        while let Some(r) = stack.pop() {
            let mut x = [0u64; 3];
            x[axis] = probe;
            x[b] = r[0];
            x[cc] = r[2];
            let n = self.locate(x).expect("the leaves cover the domain");
            let pb1 = r[1].min(n.hi(b));
            let pc1 = r[3].min(n.hi(cc));
            out.push((n, [r[0], pb1, r[2], pc1]));
            if pb1 < r[1] {
                stack.push([pb1, r[1], r[2], r[3]]);
            }
            if pc1 < r[3] {
                stack.push([r[0], pb1, pc1, r[3]]);
            }
        }
        out
    }
    /// [`Tree::across`] with every leaf once: `across` splits the face by what it found first, so a
    /// large neighbour can come in several adjacent pieces. Its pieces make up the whole
    /// rectangle it shares with `c`, which is what is returned for it.
    fn across_whole(&self, lat: &Lattice, c: &Leaf, axis: usize, plus: bool) -> Vec<(Leaf, [u64; 4])> {
        let mut out: Vec<(Leaf, [u64; 4])> = Vec::new();
        for (n, r) in self.across(lat, c, axis, plus) {
            match out.iter_mut().find(|(m, _)| *m == n) {
                Some((_, q)) => *q = [q[0].min(r[0]), q[1].max(r[1]), q[2].min(r[2]), q[3].max(r[3])],
                None => out.push((n, r)),
            }
        }
        out
    }
}

/// Distance of the integer `[lo, hi)` interval, in physical units, from `[z0, z1]`.
fn gap(lo: f64, hi: f64, z0: f64, z1: f64) -> f64 {
    (z0 - hi).max(lo - z1).max(0.0)
}

/// Doublings `m` of a size `h` at distance `d` from where `h` is asked for, keeping `n` cells of
/// each size: the region of sizes up to `h·2^m` reaches `n·h·(2^(m+1) − 2)`.
/// Widest flat band cell outside the band's horizontal extent, as width over height.
const FLAT_MAX_ASPECT: f64 = 16.0;

fn doublings(d: f64, h: f64, n: f64) -> i32 {
    if d <= 0.0 {
        return 0;
    }
    ((d / (n * h) + 2.0).log2().ceil() as i32 - 1).max(0)
}

/// Reach of sizes up to `h·2^m`.
fn reach(m: i32, h: f64, n: f64) -> f64 {
    n * h * (2f64.powi(m + 1) - 2.0)
}

struct Sources<'a> {
    spec: &'a OctreeSpec,
    surf: Vec<(f64, Bvh, &'a [[V3; 3]])>,
    /// The volumes whose cells are at most [`OctreeSpec::fill`] (none without it).
    filled: Vec<SurfaceIndex>,
}

impl Sources<'_> {
    /// Axes along which leaf `c` is larger than wanted.
    fn split_axes(&self, lat: &Lattice, c: &Leaf) -> [bool; 3] {
        let n = self.spec.buffer_layers.max(1) as f64;
        let lo: V3 = [0, 1, 2].map(|a| lat.coord(a, c.lo(a)));
        let hi: V3 = [0, 1, 2].map(|a| lat.coord(a, c.hi(a)));
        let size: V3 = [0, 1, 2].map(|a| hi[a] - lo[a]);
        let mut want = [f64::INFINITY; 3];
        if let Some(b) = &self.spec.band {
            let dzg = gap(lo[2], hi[2], b.z - b.half_thickness, b.z + b.half_thickness);
            let [x0, y0, x1, y1] =
                b.horizontal
                    .unwrap_or([self.spec.min[0], self.spec.min[1], self.spec.max[0], self.spec.max[1]]);
            let dh = gap(lo[0], hi[0], x0, x1).max(gap(lo[1], hi[1], y0, y1));
            let mz = doublings(dzg, b.dz, n);
            let m = mz.max(doublings(dh, b.dx, n));
            let f = 2f64.powi(m);
            want = if self.spec.band_flat_outside {
                // Flat outside: the vertical size stays and the cells widen, up to 16 times
                // their height.
                let hz = b.dz * 2f64.powi(mz);
                let h = (b.dx * f).min(FLAT_MAX_ASPECT * hz).max(b.dx);
                [h, h, hz]
            } else {
                [b.dx * f, b.dx * f, b.dz * f]
            };
        }
        for bx in &self.spec.boxes {
            let d = (0..3)
                .map(|a| gap(lo[a], hi[a], bx.min[a], bx.max[a]))
                .fold(0.0, f64::max);
            let h = bx.size * 2f64.powi(doublings(d, bx.size, n));
            for w in &mut want {
                *w = w.min(h);
            }
        }
        for sp in &self.spec.spheres {
            let q: V3 = [0, 1, 2].map(|a| sp.centre[a].clamp(lo[a], hi[a]));
            let d = (norm(sub(q, sp.centre)) - sp.radius).max(0.0);
            let h = sp.size * 2f64.powi(doublings(d, sp.size, n));
            for w in &mut want {
                *w = w.min(h);
            }
        }
        let cylinders = self.spec.cylinders.iter().map(|c| (c.gap(lo, hi), c.size));
        let turned = self.spec.turned_boxes.iter().map(|b| (b.gap(lo, hi), b.size));
        for (d, size) in cylinders.chain(turned) {
            let h = size * 2f64.powi(doublings(d, size, n));
            for w in &mut want {
                *w = w.min(h);
            }
        }
        let mut axes = [0, 1, 2].map(|a| size[a] > want[a] * (1.0 + 1e-9));
        for (h, bvh, tris) in &self.surf {
            for a in 0..3 {
                if axes[a] || size[a] <= h * (1.0 + 1e-9) {
                    continue;
                }
                // the largest m with h·2^m < size: is the surface within reach of that size?
                let m = ((size[a] / h).log2() - 1e-9).ceil() as i32 - 1;
                let q = Aabb { lo, hi }.inflate(reach(m, *h, n));
                let mut hit = false;
                bvh.query_box(&q, |t| {
                    if !hit && tri_box(&tris[t], &q) {
                        hit = true;
                    }
                });
                axes[a] = hit;
            }
        }
        if let Some(h) = self.spec.fill.filter(|_| !self.filled.is_empty()) {
            let large = [0, 1, 2].map(|a| !axes[a] && size[a] > h * (1.0 + 1e-9));
            // a cell the surfaces leave this large crosses none of them, so its centre speaks for it
            if large.contains(&true) && self.filled.iter().any(|v| v.inside([0, 1, 2].map(|a| 0.5 * (lo[a] + hi[a])))) {
                (0..3).for_each(|a| axes[a] |= large[a]);
            }
        }
        for (a, ax) in axes.iter_mut().enumerate() {
            *ax &= c.l[a] < lat.max_level[a];
        }
        axes
    }
}

/// Make the castellated mesh.
pub fn generate(spec: &OctreeSpec) -> Result<OctreeMesh, MeshError> {
    generate_with(spec, &Progress::NONE)
}

/// Make the castellated mesh, reporting the refine stage to `progress` and stopping when it is
/// cancelled (it looks every few thousand cells).
/// The refined leaves of a spec: the root grid, halved where the sources ask, 2:1 balanced.
fn refine_tree(spec: &OctreeSpec, progress: &Progress) -> Result<(Lattice, Tree), MeshError> {
    progress.at(Stage::Refine, 0.0);
    for a in 0..3 {
        if spec.max[a].is_nan() || spec.min[a].is_nan() || spec.max[a] <= spec.min[a] {
            return Err(MeshError::Topology("the domain box is empty".into()));
        }
    }
    if spec.base_size.is_nan() || spec.base_size <= 0.0 {
        return Err(MeshError::Topology("the base size must be positive".into()));
    }
    let lat = Lattice::new(spec);
    // before the first cube is made: this many would end the program for want of memory
    if lat.n0.iter().fold(1, |n: u64, &k| n.saturating_mul(k)) > spec.max_cells as u64 {
        return Err(too_many(spec));
    }
    let sources = Sources {
        spec,
        surf: spec
            .surfaces
            .iter()
            .filter_map(|s| {
                let h = s.size?;
                let bvh = Bvh::new(s.triangles.iter().map(|t| Aabb::of_points(t.iter())).collect());
                Some((h, bvh, s.triangles.as_slice()))
            })
            .collect(),
        filled: if spec.fill.is_some() { filled(spec) } else { vec![] },
    };

    // refine
    let mut tree = Tree {
        leaves: HashSet::new(),
        levels: HashSet::new(),
    };
    let mut work = Vec::new();
    for i in 0..lat.n0[0] {
        for j in 0..lat.n0[1] {
            for k in 0..lat.n0[2] {
                work.push(Leaf {
                    l: [0; 3],
                    i: [i, j, k],
                });
            }
        }
    }

    // how far refining is, against the cells expected (when they are known)
    let expected = progress.expected();
    let mut popped = 0usize;
    while let Some(c) = work.pop() {
        popped += 1;
        if popped.is_multiple_of(4096) {
            progress.check()?;
            if expected > 0 {
                progress.at(Stage::Refine, 0.6 * (tree.leaves.len() as f64 * spec.cells_per_cube.max(1.0) / expected as f64).min(1.0));
            }
        }
        let axes = sources.split_axes(&lat, &c);
        if axes.iter().any(|&x| x) {
            work.extend(c.split(axes));
        } else {
            tree.insert(c);
            if tree.leaves.len() > spec.max_cells {
                return Err(too_many(spec));
            }
        }
    }

    progress.at(Stage::Refine, 0.6);
    balance(&lat, &mut tree, spec, progress, Vec::new())?;
    Ok((lat, tree))
}

fn too_many(spec: &OctreeSpec) -> MeshError {
    // the limit is on cubes; the words are about cells of the mesh made
    let n = spec.max_cells;
    let cells = (n as f64 * spec.cells_per_cube.max(1.0)).round() as usize;
    let limit = if cells >= 1_000_000 && cells.is_multiple_of(1_000_000) {
        format!("{} million", cells / 1_000_000)
    } else if cells >= 1_000_000 {
        format!("{:.1} million", cells as f64 / 1e6)
    } else {
        cells.to_string()
    };
    MeshError::Topology(format!("the mesh would have more than {limit} cells, the mesher's limit: a larger base size or larger refinement sizes keep it under"))
}

// Reapply 2:1 balance after changing wall owners. Axes are collected before
// any split, so the result is independent of hash iteration order.
fn balance(lat: &Lattice, tree: &mut Tree, spec: &OctreeSpec, progress: &Progress, mut changed: Vec<Leaf>) -> Result<(), MeshError> {
    loop {
        progress.check()?;
        let mut to_split: HashMap<Leaf, [bool; 3]> = HashMap::new();
        // The original tree needs a full pass. After splitting a balanced
        // tree, only fresh children can be on the finer side of a new
        // violation. Further passes use the full tree for generality.
        let mut scan = |c: &Leaf| {
            for axis in 0..3 {
                for plus in [false, true] {
                    for (n, _) in tree.across(lat, c, axis, plus) {
                        for a in 0..3 {
                            if n.l[a] + 1 < c.l[a] {
                                to_split.entry(n).or_default()[a] = true;
                            }
                        }
                    }
                }
            }
        };
        if changed.is_empty() {
            for c in &tree.leaves {
                scan(c);
            }
        } else {
            for c in changed.drain(..) {
                scan(&c);
            }
        }
        if to_split.is_empty() {
            break;
        }
        for (c, axes) in to_split {
            tree.leaves.remove(&c);
            for d in c.split(axes) {
                tree.insert(d);
            }
            if tree.leaves.len() > spec.max_cells {
                return Err(too_many(spec));
            }
        }
    }
    tree.levels.retain(|l| tree.leaves.iter().any(|c| c.l == *l));
    Ok(())
}

pub fn generate_with(spec: &OctreeSpec, progress: &Progress) -> Result<OctreeMesh, MeshError> {
    generate_impl(spec, progress, false, false).map(|(out, _)| out)
}

/// One local correction before assembling any polygons. Return the number of
/// wall owners split directly, excluding any neighbours split for balance.
pub fn generate_wall_resolved(spec: &OctreeSpec, progress: &Progress) -> Result<(OctreeMesh, usize), MeshError> {
    generate_impl(spec, progress, true, false)
}

fn generate_impl(spec: &OctreeSpec, progress: &Progress, resolve: bool, diagonal: bool) -> Result<(OctreeMesh, usize), MeshError> {
    let (lat, mut tree) = refine_tree(spec, progress)?;

    // remove cells inside bodies
    progress.check()?;
    progress.at(Stage::Refine, 0.75);
    let plane = spec.two_d.then_some([0.0, 0.0, 1.0]);
    let solids: Vec<SurfaceIndex> = solid_triangles(spec)
        .into_iter()
        .map(|t| SurfaceIndex::from_triangles(t, plane))
        .collect();
    // the volumes the mesh fills (none: the box around the solids)
    let volumes = filled(spec);
    let bounds_the_fluid = |i: usize, s: &Surface| s.remove_inside || spec.volumes.iter().any(|g| g.contains(&i));
    let bodies: Vec<&Surface> = spec.surfaces.iter().enumerate().filter(|(i, s)| bounds_the_fluid(*i, s)).map(|(_, s)| s).collect();
    let open: Vec<bool> = spec.surfaces.iter().enumerate().filter(|(i, s)| bounds_the_fluid(*i, s)).map(|(i, _)| spec.open.contains(&i)).collect();
    let all_tris: Vec<([V3; 3], usize)> = bodies
        .iter()
        .enumerate()
        .flat_map(|(k, s)| s.triangles.iter().map(move |t| (*t, k)))
        .collect();
    let body_bvh = Bvh::new(all_tris.iter().map(|(t, _)| Aabb::of_points(t.iter())).collect());
    let closest = |c: V3, r0: f64| -> usize {
        if bodies.len() <= 1 {
            return 0;
        }
        let mut r = 2.0 * r0;
        loop {
            let mut best = (f64::INFINITY, 0);
            body_bvh.query_box(&Aabb { lo: c, hi: c }.inflate(r), |t| {
                let d = point_triangle(c, &all_tris[t].0);
                if d < best.0 {
                    best = (d, all_tris[t].1);
                }
            });
            if best.0.is_finite() || r > 1e3 * r0 * (1 << 20) as f64 {
                return best.1;
            }
            r *= 4.0;
        }
    };
    // The surface that a face of the stepped wall stands for: the nearest of those within reach that face the way it
    // does, and else the nearest, and whether it is that. The side of a cell just under the eaves is wall, however near
    // the roof is.
    let stands_for = |pts: &[V3]| -> (usize, bool) {
        if bodies.len() <= 1 {
            return (0, false);
        }
        let c = scale(pts.iter().fold([0.0; 3], |s, &p| add(s, p)), 1.0 / pts.len() as f64);
        let r0 = pts.iter().map(|&p| norm(sub(p, c))).fold(0.0, f64::max).max(1e-12);
        let area = (0..pts.len()).fold([0.0; 3], |s, i| add(s, cross(sub(pts[i], c), sub(pts[(i + 1) % pts.len()], c))));
        let (r, mut best) = (1.5 * r0, (f64::INFINITY, 0));
        body_bvh.query_box(&Aabb { lo: c, hi: c }.inflate(r), |t| {
            let (t, k) = &all_tris[t];
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            if dot(n, area).abs() > 0.5 * norm(n) * norm(area) {
                let d = point_triangle(c, t);
                if d <= r && d < best.0 {
                    best = (d, *k);
                }
            }
        });
        if best.0.is_finite() { (best.1, false) } else { (closest(c, r0), true) }
    };
    let centre = |c: &Leaf| -> V3 { [0, 1, 2].map(|a| lat.coord(a, c.lo(a) + c.span(a) / 2)) };
    // the middle of a thin solid on the line between two points of the fluid (what is thin: `thin.rs`)
    let between = |from: V3, to: V3| -> Option<f64> {
        let d = sub(to, from);
        let shallow = |at: f64, into: V3| {
            let mut hit = false;
            let into = scale(into, norm(d));
            let from = add(from, scale(d, at));
            body_bvh.query_ray(from, into, 1.0, |t| hit |= segment_triangle(from, into, &all_tris[t].0).is_some_and(|at| at > 1e-6));
            hit
        };
        let (mut first, mut last) = ((f64::INFINITY, [0.0; 3]), (f64::NEG_INFINITY, [0.0; 3]));
        body_bvh.query_ray(from, d, 1.0, |t| {
            let t = &all_tris[t].0;
            if let Some(at) = segment_triangle(from, d, t) {
                if at < first.0 || at > last.0 {
                    let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                    let n = scale(n, dot(n, d).signum() / norm(n).max(1e-300));
                    if at < first.0 {
                        first = (at, n);
                    }
                    if at > last.0 {
                        last = (at, n);
                    }
                }
            }
        });
        let thin = || dot(first.1, last.1) >= thin::ALIKE || shallow(first.0, first.1) || shallow(last.0, scale(last.1, -1.0));
        (last.0 - first.0 > 1e-6 && thin()).then_some(0.5 * (first.0 + last.0))
    };
    let near = |b: &Aabb| {
        let mut any = false;
        body_bvh.query_box(b, |_| any = true);
        any
    };
    let classify = |tree: &Tree| {
        let mut leaves: Vec<Leaf> = tree.leaves.iter().copied().collect();
        leaves.sort_by_key(|c| (c.lo(2), c.lo(1), c.lo(0)));
        let mut kept: Vec<bool> = {
            use rayon::prelude::*;
            leaves
                .par_iter()
                .map(|c| {
                    let x = centre(c);
                    !solids.iter().any(|s| s.inside(x)) && (volumes.is_empty() || volumes.iter().any(|v| v.inside(x)))
                })
                .collect()
        };
        let closed = if resolve && !diagonal { thin::close(&lat, tree, &leaves, &mut kept, if spec.two_d { 2 } else { 3 }, near, between) } else { HashSet::new() };
        (leaves, kept, closed)
    };
    let (mut leaves, mut kept, mut closed) = classify(&tree);
    let mut refined = 0;
    if resolve && bodies.iter().any(|b| b.size.is_some()) {
        // Centre removal exposes some coarse fluid cells that do not
        // intersect the CAD surface. Walk from the removed side to find
        // exactly those interfaces (never the outer domain or a zone).
        let removed: HashSet<_> = leaves.iter().zip(&kept).filter_map(|(&c, &keep)| (!keep).then_some(c)).collect();
        let mut split = HashMap::<Leaf, [bool; 3]>::new();
        for (i, solid) in removed.iter().enumerate() {
            if i.is_multiple_of(4096) {
                progress.check()?;
            }
            for axis in 0..3 {
                let (b, d) = ((axis + 1) % 3, (axis + 2) % 3);
                for plus in [false, true] {
                    for (c, [u, v, w, x]) in tree.across(&lat, solid, axis, plus) {
                        if removed.contains(&c) {
                            continue;
                        }
                        let mut mid = [0.0; 3];
                        mid[axis] = lat.coord(axis, if plus { solid.hi(axis) } else { solid.lo(axis) });
                        mid[b] = 0.5 * (lat.coord(b, u) + lat.coord(b, v));
                        mid[d] = 0.5 * (lat.coord(d, w) + lat.coord(d, x));
                        let radius = 0.5 * (lat.coord(b, v) - lat.coord(b, u)).hypot(lat.coord(d, x) - lat.coord(d, w));
                        if let Some(h) = bodies[closest(mid, radius.max(1e-12))].size {
                            for a in 0..3 {
                                let size = lat.h0[a] / 2f64.powi(c.l[a] as i32);
                                if c.l[a] < lat.max_level[a] && size > h * (1.0 + 1e-9) {
                                    split.entry(c).or_default()[a] = true;
                                }
                            }
                        }
                    }
                }
            }
        }
        refined = split.len();
        if refined > 0 {
            drop(removed);
            drop(leaves);
            drop(kept);
            let mut changed = Vec::new();
            for (c, axes) in split {
                tree.leaves.remove(&c);
                for child in c.split(axes) {
                    tree.insert(child);
                    changed.push(child);
                }
                if tree.leaves.len() > spec.max_cells {
                    return Err(too_many(spec));
                }
            }
            balance(&lat, &mut tree, spec, progress, changed)?;
            (leaves, kept, closed) = classify(&tree);
        }
    }
    let cuts = if diagonal {
        diagonal::detect(&lat, &leaves, &mut kept, &all_tris, &body_bvh, &solids, progress)?
    } else {
        HashMap::new()
    };
    let area: Vec<f64> = bodies.iter().map(|s| s.triangles.iter().map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum()).collect();
    // The first surface on the way from `from` along `d`: how far (0 to 1) and which triangle. Of
    // surfaces that lie on each other (a pipe's lid against the face of the tank it ends at) a wall
    // closes what the flow would cross, and the smaller of two openings is the one there is.
    let first_hit = |from: V3, d: V3| -> Option<(f64, usize)> {
        let mut hits: Vec<(f64, usize)> = Vec::new();
        body_bvh.query_ray(from, d, 1.0, |t| hits.extend(segment_triangle(from, d, &all_tris[t].0).map(|at| (at, t))));
        let first = hits.iter().map(|h| h.0).fold(f64::INFINITY, f64::min);
        let rank = |t: usize| {
            let k = all_tris[t].1;
            (open[k], if open[k] { area[k] } else { 0.0 }, k, t)
        };
        hits.into_iter().filter(|h| h.0 <= first + 1e-6).min_by(|a, b| rank(a.1).partial_cmp(&rank(b.1)).unwrap_or(std::cmp::Ordering::Equal))
    };
    // The surface nearest to `x`, and of surfaces as near as each other (past the edge where they
    // meet they all are) the one that lies most across `axis`.
    let facing = |x: V3, axis: usize, r0: f64| -> usize {
        let mut r = r0;
        loop {
            let mut near: Vec<(f64, usize)> = Vec::new();
            body_bvh.query_box(&Aabb { lo: x, hi: x }.inflate(r), |t| near.push((point_triangle(x, &all_tris[t].0), t)));
            let least = near.iter().map(|h| h.0).fold(f64::INFINITY, f64::min);
            if least <= r || r > 1e3 * r0 * (1 << 20) as f64 {
                let across = |t: usize| {
                    let t = &all_tris[t].0;
                    let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                    n[axis].abs() / norm(n).max(1e-300)
                };
                let best = near.iter().filter(|h| h.0 <= least + 1e-3 * r0).max_by(|a, b| across(a.1).total_cmp(&across(b.1)).then(b.1.cmp(&a.1)));
                return best.map_or(0, |h| all_tris[h.1].1);
            }
            r *= 4.0;
        }
    };
    // the cells dropped and filled to make the stepped surface fit to be snapped
    let changed: HashSet<Leaf> = if diagonal {
        HashSet::new()
    } else {
        let cut = |from: V3, to: V3| {
            let d = sub(to, from);
            let (at, t) = first_hit(from, d)?;
            let (t, surface) = &all_tris[t];
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            Some(level::Crossing { surface: *surface, at: add(from, scale(d, at)), normal: scale(n, 1.0 / norm(n).max(1e-300)) })
        };
        level::level(&lat, &tree, &leaves, &mut kept, &closed, spec.two_d, volumes.is_empty(), cut, progress)?
    };
    let mut id: HashMap<Leaf, usize> = {
        let mut k = 0;
        let mut m = HashMap::new();
        for (c, keep) in leaves.iter().zip(&kept) {
            if *keep {
                m.insert(*c, k);
                k += 1;
            }
        }
        m
    };
    if id.is_empty() {
        return Err(MeshError::Topology(if volumes.is_empty() { "every cell is inside a body" } else { "no cell lies inside the fluid volume: smaller cells, or a volume that is closed" }.into()));
    }

    // faces: (axis, plane, rectangle) with the kept cells on either side
    progress.check()?;
    progress.at(Stage::Refine, 0.85);
    struct Face {
        axis: usize,
        at: u64,
        r: [u64; 4],
        cells: Vec<usize>,
        /// The surface a boundary face of a fluid volume was cut along (an index into the
        /// bodies): the one the line from the cell to what lies behind the face crosses first.
        cut: Option<usize>,
    }
    let cut = |c: &Leaf, axis: usize, plus: bool, behind: Option<&Leaf>| -> Option<usize> {
        if volumes.is_empty() {
            return None;
        }
        let from = centre(c);
        let to = match behind {
            Some(n) => centre(n),
            // the side of the box, which the volume reaches at most: a little past it
            None => {
                let mut x = from;
                x[axis] += if plus { 0.75 } else { -0.75 } * lat.h0[axis] / 2f64.powi(c.l[axis] as i32);
                x
            }
        };
        let d = sub(to, from);
        // the middle of the face the two share
        let face = || {
            let mut x = if behind.is_some_and(|n| n.span((axis + 1) % 3) < c.span((axis + 1) % 3)) { to } else { from };
            x[axis] = lat.coord(axis, if plus { c.hi(axis) } else { c.lo(axis) });
            x
        };
        // no surface lies between a cell and a stud dropped beside it, nor between the centre of a
        // filled hole and what is behind it, and a line can slip through the crack between two
        // triangles: the nearest surface
        let levelled = changed.contains(c) || behind.is_some_and(|n| changed.contains(n));
        let hit = if levelled { None } else { first_hit(from, d) };
        Some(hit.map_or_else(|| facing(face(), axis, norm(d)), |h| all_tris[h.1].1))
    };
    let mut faces = Vec::new();
    for c in &leaves {
        let me = id.get(c).copied();
        for axis in 0..3 {
            let (b, cc) = ((axis + 1) % 3, (axis + 2) % 3);
            let full = [c.lo(b), c.hi(b), c.lo(cc), c.hi(cc)];
            if c.lo(axis) == 0 {
                if let Some(m) = me {
                    faces.push(Face {
                        axis,
                        at: 0,
                        r: full,
                        cells: vec![m],
                        cut: cut(c, axis, false, None),
                    });
                }
            }
            if c.hi(axis) == lat.end(axis) {
                if let Some(m) = me {
                    faces.push(Face {
                        axis,
                        at: c.hi(axis),
                        r: full,
                        cells: vec![m],
                        cut: cut(c, axis, true, None),
                    });
                }
                continue;
            }
            for (n, r) in tree.across(&lat, c, axis, true) {
                let other = id.get(&n).copied();
                let cells: Vec<usize> = me.into_iter().chain(other).collect();
                if !cells.is_empty() {
                    faces.push(Face {
                        axis,
                        at: c.hi(axis),
                        r,
                        cells,
                        cut: match (me, other) {
                            (Some(_), None) => cut(c, axis, true, Some(&n)),
                            (None, Some(_)) => cut(&n, axis, false, Some(c)),
                            _ => None,
                        },
                    });
                }
            }
        }
    }
    // of a fluid volume's cells, those the flow reaches
    let mut warnings = band_warnings(spec);
    if !volumes.is_empty() {
        let links = faces.iter().filter(|f| f.cells.len() == 2).map(|f| (f.cells[0], f.cells[1]));
        let mouths = faces.iter().filter(|f| f.cut.is_some_and(|k| open[k])).map(|f| f.cells[0]);
        let mut size = vec![0.0; id.len()];
        for (c, &i) in &id {
            size[i] = [0, 1, 2].iter().map(|&a| lat.h0[a] / 2f64.powi(c.l[a] as i32)).product();
        }
        let (reached, pockets) = reached_by_the_flow(&size, links, mouths, open.iter().any(|&o| o))?;
        let lost = reached.iter().filter(|r| !**r).count();
        if lost > 0 {
            let mut k = 0;
            let new: Vec<usize> = reached
                .iter()
                .map(|&r| {
                    k += usize::from(r);
                    k.wrapping_sub(1)
                })
                .collect();
            id.retain(|_, i| reached[*i]);
            id.values_mut().for_each(|i| *i = new[*i]);
            // both cells of an inner face are in one piece
            faces.retain(|f| reached[f.cells[0]]);
            for f in &mut faces {
                f.cells.iter_mut().for_each(|c| *c = new[*c]);
            }
            warnings.push(format!(
                "{lost} cells in {pockets} {} that the flow does not reach were left out: smaller cells there keep a passage open that is narrower than a cell",
                if pockets == 1 { "pocket" } else { "pockets" }
            ));
        }
    }

    // points, and the points on every lattice line for the hanging nodes
    let corner = |f: &Face, u: u64, v: u64| -> [u64; 3] {
        let mut x = [0; 3];
        x[f.axis] = f.at;
        x[(f.axis + 1) % 3] = u;
        x[(f.axis + 2) % 3] = v;
        x
    };
    let mut seen: HashSet<[u64; 3]> = HashSet::new();
    let mut lines: HashMap<(usize, u64, u64), Vec<u64>> = HashMap::new();
    for f in &faces {
        for (u, v) in [(f.r[0], f.r[2]), (f.r[1], f.r[2]), (f.r[1], f.r[3]), (f.r[0], f.r[3])] {
            let x = corner(f, u, v);
            if seen.insert(x) {
                for a in 0..3 {
                    lines.entry((a, x[(a + 1) % 3], x[(a + 2) % 3])).or_default().push(x[a]);
                }
            }
        }
    }
    let mut pid: HashMap<[u64; 3], usize> = HashMap::new();
    let mut points = Vec::new();
    for l in lines.values_mut() {
        l.sort_unstable();
        l.dedup();
    }
    for f in &faces {
        for (u, v) in [(f.r[0], f.r[2]), (f.r[1], f.r[2]), (f.r[1], f.r[3]), (f.r[0], f.r[3])] {
            let x = corner(f, u, v);
            pid.entry(x).or_insert_with(|| {
                points.push([0, 1, 2].map(|a| lat.coord(a, x[a])));
                points.len() - 1
            });
        }
    }
    let on_line = |a: usize, x: [u64; 3], from: u64, to: u64, out: &mut Vec<usize>| {
        // points on the line through x along axis a, from `from` (included) towards `to` (excluded)
        let l = &lines[&(a, x[(a + 1) % 3], x[(a + 2) % 3])];
        let mut y = x;
        if from < to {
            let s = l.partition_point(|&v| v < from);
            for &v in l[s..].iter().take_while(|&&v| v < to) {
                y[a] = v;
                out.push(pid[&y]);
            }
        } else {
            let s = l.partition_point(|&v| v <= from);
            for &v in l[..s].iter().rev().take_while(|&&v| v > to) {
                y[a] = v;
                out.push(pid[&y]);
            }
        }
    };
    // the sides of the box bound the flow around the parts, not a volume inside them
    let n_sides = if !volumes.is_empty() { 0 } else if spec.two_d { 4 } else { 6 };
    let tol: V3 = [0, 1, 2].map(|a| 1e-9 * (spec.max[a] - spec.min[a]));
    // the patch of the side of the box that a face is on
    let side = |pts: &[V3]| -> Option<usize> {
        let on = |a: usize, x: f64| pts.iter().all(|p| (p[a] - x).abs() < tol[a]);
        let a = (0..3).filter(|&a| n_sides > 0 || spec.two_d && a == 2).find(|&a| on(a, spec.min[a]) || on(a, spec.max[a]))?;
        Some(if spec.two_d && a == 2 { n_sides } else { 2 * a + usize::from(on(a, spec.max[a])) })
    };
    let mut cells: Vec<Vec<Vec<usize>>> = vec![Vec::new(); id.len()];
    // the faces of the stepped wall with the surface each stands for: the one a fluid volume was cut along there, and
    // round parts with several surfaces the one it is laid on
    let mut skin: Vec<level::Skin> = Vec::new();
    for f in &faces {
        let (b, cc) = ((f.axis + 1) % 3, (f.axis + 2) % 3);
        let [b0, b1, c0, c1] = f.r;
        let mut poly = Vec::new();
        on_line(b, corner(f, b0, c0), b0, b1, &mut poly);
        on_line(cc, corner(f, b1, c0), c0, c1, &mut poly);
        on_line(b, corner(f, b1, c1), b1, b0, &mut poly);
        on_line(cc, corner(f, b0, c1), c1, c0, &mut poly);
        if let Some(k) = f.cut {
            skin.push(level::Skin { points: poly.clone(), on: k, cell: f.cells[0], rise: false });
        } else if volumes.is_empty() && bodies.len() > 1 && f.cells.len() == 1 {
            let pts: Vec<V3> = poly.iter().map(|&p| points[p]).collect();
            if side(&pts).is_none() {
                let (on, rise) = stands_for(&pts);
                skin.push(level::Skin { points: poly.clone(), on, cell: f.cells[0], rise });
            }
        }
        if diagonal && f.cells.iter().any(|c| cuts.contains_key(c)) {
            diagonal::partition(&cuts, &points, &mut cells, &f.cells, &poly)?;
            continue;
        }
        for &c in &f.cells {
            cells[c].push(poly.clone());
        }
    }

    if diagonal {
        diagonal::close(&cuts, &mut cells, &mut points)?;
    }
    level::tidy_rims(&points, &mut skin, |x, k, r| {
        let mut least = f64::INFINITY;
        body_bvh.query_box(&Aabb { lo: x, hi: x }.inflate(r), |t| {
            if all_tris[t].1 == k {
                least = least.min(point_triangle(x, &all_tris[t].0));
            }
        });
        least
    });
    let laid_on: HashMap<Vec<usize>, usize> = skin
        .into_iter()
        .map(|mut s| {
            s.points.sort_unstable();
            (s.points, s.on)
        })
        .collect();
    // patches
    progress.check()?;
    progress.at(Stage::Refine, 0.95);
    let mut patches: Vec<PatchSpec> = Vec::new();
    let sides = [
        "domain/x-",
        "domain/x+",
        "domain/y-",
        "domain/y+",
        "domain/z-",
        "domain/z+",
    ];
    for s in &sides[..n_sides] {
        patches.push(PatchSpec::new(*s, PatchKind::Patch));
    }
    if spec.two_d {
        patches.push(PatchSpec::new("frontAndBack", PatchKind::Empty));
    }
    let first_body = patches.len();

    for (s, &open) in bodies.iter().zip(&open) {
        patches.push(PatchSpec::new(s.name.clone(), if open { PatchKind::Patch } else { PatchKind::Wall }));
    }

    let mesh = build(points, &cells, &patches, |ids, pts| {
        if !laid_on.is_empty() {
            let mut key = ids.to_vec();
            key.sort_unstable();
            if let Some(k) = laid_on.get(&key) {
                return first_body + k;
            }
        }
        side(pts).unwrap_or_else(|| first_body + stands_for(pts).0)
    })?;
    if diagonal {
        diagonal::verify(&mesh, first_body, &all_tris, &body_bvh)?;
    }

    let mut count: HashMap<[u8; 3], usize> = HashMap::new();
    for c in id.keys() {
        *count.entry(c.l).or_default() += 1;
    }
    let mut sizes: Vec<(V3, usize)> = count
        .into_iter()
        .map(|(l, n)| ([0, 1, 2].map(|a| lat.h0[a] / 2f64.powi(l[a] as i32)), n))
        .collect();
    sizes.sort_by(|a, b| (a.0[0] * a.0[1] * a.0[2]).total_cmp(&(b.0[0] * b.0[1] * b.0[2])));
    Ok((OctreeMesh {
        mesh,
        sizes,
        warnings,
    }, if diagonal { cuts.len() } else { refined }))
}

/// Which cells of a fluid volume the flow reaches: those of the pieces with a cell at one of the
/// `mouths` (cells next to an inlet, an outlet or another surface the flow crosses), or, in a
/// volume without any (`has_mouths` false), those of the largest piece. `size` is each cell's
/// volume and `links` the pairs of cells that share a face. Returns them with the number of pieces
/// left out.
fn reached_by_the_flow(size: &[f64], links: impl Iterator<Item = (usize, usize)>, mouths: impl Iterator<Item = usize>, has_mouths: bool) -> Result<(Vec<bool>, usize), MeshError> {
    let mut parent: Vec<usize> = (0..size.len()).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    for (a, b) in links {
        let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
        parent[ra.max(rb)] = ra.min(rb);
    }
    let piece: Vec<usize> = (0..size.len()).map(|c| root(&mut parent, c)).collect();
    let mut on = vec![false; size.len()];
    if has_mouths {
        for c in mouths {
            on[piece[c]] = true;
        }
        if !on.iter().any(|&o| o) {
            return Err(MeshError::Topology("no cell of the fluid volume lies at an inlet or an outlet: smaller cells, or surfaces the flow crosses that bound the volume".into()));
        }
    } else {
        let mut volume = vec![0.0; size.len()];
        for (c, &r) in piece.iter().enumerate() {
            volume[r] += size[c];
        }
        // the first of the largest, so the same volume gives the same mesh
        if let Some(r) = (0..size.len()).max_by(|&a, &b| volume[a].total_cmp(&volume[b]).then(b.cmp(&a))) {
            on[r] = true;
        }
    }
    let pockets = piece.iter().enumerate().filter(|&(c, &r)| c == r && !on[r]).count();
    Ok((piece.iter().map(|&r| on[r]).collect(), pockets))
}

/// Where the segment from `o` to `o + d` crosses triangle `t` (0 at `o`, 1 at its end), its edges
/// included (Möller and Trumbore).
pub(crate) fn segment_triangle(o: V3, d: V3, t: &[V3; 3]) -> Option<f64> {
    let (e1, e2) = (sub(t[1], t[0]), sub(t[2], t[0]));
    let p = cross(d, e2);
    let det = dot(e1, p);
    if det.abs() <= 1e-14 * norm(e1) * norm(e2) * norm(d) {
        return None;
    }
    let s = sub(o, t[0]);
    let u = dot(s, p) / det;
    let q = cross(s, e1);
    let v = dot(d, q) / det;
    const E: f64 = 1e-9;
    if u < -E || v < -E || u + v > 1.0 + E {
        return None;
    }
    let at = dot(e2, q) / det;
    (-E..=1.0 + E).contains(&at).then_some(at)
}

/// The leaves of the octree as a lattice of tetrahedra, before any surface cuts it.
///
/// Each leaf has a node at its centre. Across every face between two leaves, the segment between
/// their centres is the axis of a bipyramid whose equator is the shared face (the smaller one of
/// the two where the leaves differ in size, with the hanging nodes on its edges): the bipyramid
/// is cut into one tetrahedron for each edge of the equator. At the domain boundary the leaf's
/// pyramid over its face gets a node at the face centre as its second apex. Every face is
/// triangulated by its own nodes, so the tetrahedra of neighbouring leaves meet exactly. Where
/// the leaves are all one size this is the body-centred cubic lattice, whose dual cells are the
/// 14-sided truncated octahedra.
#[derive(Debug)]
pub struct BccLattice {
    pub points: Vec<V3>,
    pub tets: Vec<[usize; 4]>,
    /// Number of leaves of each size, as in [`OctreeMesh::sizes`].
    pub sizes: Vec<(V3, usize)>,
    pub warnings: Vec<String>,
}

/// Refine the octree of `spec` (sizes, buffer layers, 2:1 balance) and make its tetrahedral
/// lattice. The bodies of the spec play no part here: the lattice covers the whole domain.
pub fn bcc_lattice(spec: &OctreeSpec, progress: &Progress) -> Result<BccLattice, MeshError> {
    if spec.two_d {
        return Err(MeshError::Topology("the tetrahedral lattice has no 2D form".into()));
    }
    let (lat, tree) = refine_tree(spec, progress)?;
    progress.at(Stage::Refine, 0.8);
    lattice_of(&lat, &tree, band_warnings(spec), progress)
}

/// The tetrahedral lattice of the leaves of `tree`.
fn lattice_of(lat: &Lattice, tree: &Tree, warnings: Vec<String>, progress: &Progress) -> Result<BccLattice, MeshError> {
    let mut leaves: Vec<Leaf> = tree.leaves.iter().copied().collect();
    leaves.sort_by_key(|c| (c.lo(2), c.lo(1), c.lo(0), c.l));
    let index: HashMap<Leaf, usize> = leaves.iter().enumerate().map(|(i, c)| (*c, i)).collect();
    // the faces: one for every pair of leaves that share a rectangle, and one for every leaf
    // face on the domain boundary
    struct Face {
        axis: usize,
        at: u64,
        r: [u64; 4],
        a: usize,
        b: Option<usize>,
    }
    let mut faces: Vec<Face> = Vec::new();
    for (ia, c) in leaves.iter().enumerate() {
        for axis in 0..3 {
            let (b, cc) = ((axis + 1) % 3, (axis + 2) % 3);
            let full = [c.lo(b), c.hi(b), c.lo(cc), c.hi(cc)];
            if c.lo(axis) == 0 {
                faces.push(Face { axis, at: 0, r: full, a: ia, b: None });
            }
            if c.hi(axis) == lat.end(axis) {
                faces.push(Face { axis, at: c.hi(axis), r: full, a: ia, b: None });
                continue;
            }
            // the bipyramid over a shared rectangle needs the whole of it (its axis would lie on
            // the edge between two pieces)
            for (n, r) in tree.across_whole(lat, c, axis, true) {
                faces.push(Face { axis, at: c.hi(axis), r, a: ia, b: Some(index[&n]) });
            }
        }
    }
    progress.check()?;
    // the nodes of the face rectangles, and the nodes on every lattice line (the hanging ones)
    let corner = |f: &Face, u: u64, v: u64| -> [u64; 3] {
        let mut x = [0; 3];
        x[f.axis] = f.at;
        x[(f.axis + 1) % 3] = u;
        x[(f.axis + 2) % 3] = v;
        x
    };
    let corners = |f: &Face| [(f.r[0], f.r[2]), (f.r[1], f.r[2]), (f.r[1], f.r[3]), (f.r[0], f.r[3])];
    let mut seen: HashSet<[u64; 3]> = HashSet::new();
    let mut lines: HashMap<(usize, u64, u64), Vec<u64>> = HashMap::new();
    for f in &faces {
        for (u, v) in corners(f) {
            let x = corner(f, u, v);
            if seen.insert(x) {
                for a in 0..3 {
                    lines.entry((a, x[(a + 1) % 3], x[(a + 2) % 3])).or_default().push(x[a]);
                }
            }
        }
    }
    for l in lines.values_mut() {
        l.sort_unstable();
        l.dedup();
    }
    let mut pid: HashMap<[u64; 3], usize> = HashMap::new();
    let mut points: Vec<V3> = Vec::new();
    for f in &faces {
        for (u, v) in corners(f) {
            let x = corner(f, u, v);
            pid.entry(x).or_insert_with(|| {
                points.push([0, 1, 2].map(|a| lat.coord(a, x[a])));
                points.len() - 1
            });
        }
    }
    let on_line = |a: usize, x: [u64; 3], from: u64, to: u64, out: &mut Vec<usize>| {
        let l = &lines[&(a, x[(a + 1) % 3], x[(a + 2) % 3])];
        let mut y = x;
        if from < to {
            let s = l.partition_point(|&v| v < from);
            for &v in l[s..].iter().take_while(|&&v| v < to) {
                y[a] = v;
                out.push(pid[&y]);
            }
        } else {
            let s = l.partition_point(|&v| v <= from);
            for &v in l[..s].iter().rev().take_while(|&&v| v > to) {
                y[a] = v;
                out.push(pid[&y]);
            }
        }
    };
    // a node at the centre of every leaf
    let centre_of: Vec<usize> = leaves
        .iter()
        .map(|c| {
            points.push([0, 1, 2].map(|a| 0.5 * (lat.coord(a, c.lo(a)) + lat.coord(a, c.hi(a)))));
            points.len() - 1
        })
        .collect();
    let mut tets: Vec<[usize; 4]> = Vec::with_capacity(12 * leaves.len());
    for (k, f) in faces.iter().enumerate() {
        if k % 8192 == 0 {
            progress.check()?;
        }
        let (b, cc) = ((f.axis + 1) % 3, (f.axis + 2) % 3);
        let [b0, b1, c0, c1] = f.r;
        let mut poly = Vec::new();
        on_line(b, corner(f, b0, c0), b0, b1, &mut poly);
        on_line(cc, corner(f, b1, c0), c0, c1, &mut poly);
        on_line(b, corner(f, b1, c1), b1, b0, &mut poly);
        on_line(cc, corner(f, b0, c1), c1, c0, &mut poly);
        let apex = match f.b {
            Some(n) => centre_of[n],
            None => {
                let mut x = [0.0; 3];
                x[f.axis] = lat.coord(f.axis, f.at);
                x[b] = 0.5 * (lat.coord(b, b0) + lat.coord(b, b1));
                x[cc] = 0.5 * (lat.coord(cc, c0) + lat.coord(cc, c1));
                points.push(x);
                points.len() - 1
            }
        };
        let m = poly.len();
        for i in 0..m {
            tets.push([centre_of[f.a], apex, poly[i], poly[(i + 1) % m]]);
        }
    }
    let mut count: HashMap<[u8; 3], usize> = HashMap::new();
    for c in &leaves {
        *count.entry(c.l).or_default() += 1;
    }
    let mut sizes: Vec<(V3, usize)> = count
        .into_iter()
        .map(|(l, n)| ([0, 1, 2].map(|a| lat.h0[a] / 2f64.powi(l[a] as i32)), n))
        .collect();
    sizes.sort_by(|a, b| (a.0[0] * a.0[1] * a.0[2]).total_cmp(&(b.0[0] * b.0[1] * b.0[2])));
    Ok(BccLattice { points, tets, sizes, warnings })
}

/// Separating-axis test of a triangle against a box (Akenine-Möller).
fn tri_box(t: &[V3; 3], b: &Aabb) -> bool {
    let c = b.centre();
    let h: V3 = [0, 1, 2].map(|a| 0.5 * (b.hi[a] - b.lo[a]));
    let v = [sub(t[0], c), sub(t[1], c), sub(t[2], c)];
    for a in 0..3 {
        let (lo, hi) = (v[0][a].min(v[1][a]).min(v[2][a]), v[0][a].max(v[1][a]).max(v[2][a]));
        if lo > h[a] || hi < -h[a] {
            return false;
        }
    }
    let e = [sub(v[1], v[0]), sub(v[2], v[1]), sub(v[0], v[2])];
    let sep = |ax: V3| -> bool {
        if norm(ax) < 1e-300 {
            return false;
        }
        let p = [dot(v[0], ax), dot(v[1], ax), dot(v[2], ax)];
        let r = h[0] * ax[0].abs() + h[1] * ax[1].abs() + h[2] * ax[2].abs();
        p[0].min(p[1]).min(p[2]) > r || p[0].max(p[1]).max(p[2]) < -r
    };
    let n = cross(e[0], e[1]);
    if sep(n) {
        return false;
    }
    for ei in &e {
        for a in 0..3 {
            let mut u = [0.0; 3];
            u[a] = 1.0;
            if sep(cross(u, *ei)) {
                return false;
            }
        }
    }
    true
}

/// Distance from `p` to triangle `t` (Ericson, closest point on triangle).
fn point_triangle(p: V3, t: &[V3; 3]) -> f64 {
    let (a, b, c) = (t[0], t[1], t[2]);
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    let q = if d1 <= 0.0 && d2 <= 0.0 {
        a
    } else {
        let bp = sub(p, b);
        let d3 = dot(ab, bp);
        let d4 = dot(ac, bp);
        let cp = sub(p, c);
        let d5 = dot(ab, cp);
        let d6 = dot(ac, cp);
        let vc = d1 * d4 - d3 * d2;
        let vb = d5 * d2 - d1 * d6;
        let va = d3 * d6 - d5 * d4;
        if d3 >= 0.0 && d4 <= d3 {
            b
        } else if d6 >= 0.0 && d5 <= d6 {
            c
        } else if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
            add(a, scale(ab, d1 / (d1 - d3)))
        } else if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
            add(a, scale(ac, d2 / (d2 - d6)))
        } else if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
            add(b, scale(sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))))
        } else {
            let den = 1.0 / (va + vb + vc);
            add(a, add(scale(ab, vb * den), scale(ac, vc * den)))
        }
    };
    norm(sub(p, q))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build::{build, PatchSpec};
    use crate::PatchKind;

    /// A unit cube whose left half is one leaf and whose right half has two leaves split in y
    /// below z = 1/2 and one whole-y leaf above it, as a 2:1 balanced tree can: the leaf above
    /// meets the left half's face in two pieces, one on each side of the split below.
    fn staggered() -> (Lattice, Tree) {
        let lat = Lattice { min: [0.0; 3], n0: [1, 1, 1], h0: [1.0; 3], max_level: [L as u8; 3] };
        let mut tree = Tree { leaves: HashSet::new(), levels: HashSet::new() };
        for (l, i) in [
            ([1, 0, 0], [0, 0, 0]), // x < 1/2
            ([1, 1, 1], [1, 0, 0]), // x > 1/2, y < 1/2, z < 1/2
            ([1, 1, 1], [1, 1, 0]), // x > 1/2, y > 1/2, z < 1/2
            ([1, 0, 1], [1, 0, 1]), // x > 1/2, all y, z > 1/2
        ] {
            tree.insert(Leaf { l, i });
        }
        (lat, tree)
    }

    #[test]
    fn a_large_neighbour_comes_in_two_pieces_from_across_and_whole_from_across_whole() {
        let (lat, tree) = staggered();
        let left = Leaf { l: [1, 0, 0], i: [0, 0, 0] };
        let above = Leaf { l: [1, 0, 1], i: [1, 0, 1] };
        let pieces: Vec<_> = tree.across(&lat, &left, 0, true).into_iter().filter(|(n, _)| *n == above).collect();
        assert_eq!(pieces.len(), 2, "{pieces:?}");
        let whole = tree.across_whole(&lat, &left, 0, true);
        assert_eq!(whole.len(), 3, "{whole:?}");
        let half = 1u64 << (L - 1);
        let w = whole.iter().find(|(n, _)| *n == above).unwrap().1;
        assert_eq!(w, [0, 2 * half, half, 2 * half]);
    }

    #[test]
    fn the_lattice_of_staggered_leaves_has_no_flat_tetrahedra_and_conforms() {
        let (lat, tree) = staggered();
        let b = lattice_of(&lat, &tree, vec![], &Progress::NONE).unwrap();
        let vol = |t: &[usize; 4]| {
            let x = &b.points;
            dot(cross(sub(x[t[1]], x[t[0]]), sub(x[t[2]], x[t[0]])), sub(x[t[3]], x[t[0]])) / 6.0
        };
        assert!((b.tets.iter().map(|t| vol(t).abs()).sum::<f64>() - 1.0).abs() < 1e-9);
        assert!(b.tets.iter().all(|t| vol(t).abs() > 1e-9), "flat tetrahedra");
        let cells: Vec<Vec<Vec<usize>>> = b
            .tets
            .iter()
            .map(|t| vec![vec![t[1], t[2], t[3]], vec![t[0], t[3], t[2]], vec![t[0], t[1], t[3]], vec![t[0], t[2], t[1]]])
            .collect();
        let m = build(b.points.clone(), &cells, &[PatchSpec::new("all", PatchKind::Patch)], |_, _| 0).unwrap();
        let area: f64 = m.face_areas()[m.n_internal_faces()..].iter().map(|&a| norm(a)).sum();
        assert!((area - 6.0).abs() < 1e-9, "{area}");
    }
}
