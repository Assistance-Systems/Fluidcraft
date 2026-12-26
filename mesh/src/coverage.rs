// SPDX-License-Identifier: AGPL-3.0-or-later
//! Which parts of a surface a mesh does not have.
//!
//! The octree and the lattice make a cell solid when its centre is inside the part. What is
//! thinner than a cell is then lost, or left with holes that the flow goes through: a plate, a
//! mast, a cooling fin. The trimmed mesher takes a layer of cells out for a plate or a blade
//! ([`crate::octree`]), but a mast can still pass between their centres, and the lattice, the
//! polyhedra and the tetrahedra lose both. Nothing in the mesh shows it, and the run goes on with
//! the force of a smaller body. So [`Coverage`] spreads points over the surface, each with a point
//! in the solid behind it. The mesher tells which of those are in the flow, and
//! [`Coverage::lost`] adds up the surface whose solid is gone.

use crate::geom::{add, cross, dot, norm, scale, sub, V3};
use crate::search::{Aabb, Bvh, SurfaceIndex};
use crate::shells::{self, Faces, Shells};
use crate::PolyMesh;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::atomic::{AtomicBool, Ordering};

/// A point of a surface and the solid behind it.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Probe {
    /// On the surface.
    at: V3,
    /// The unit vector into the solid.
    inwards: V3,
    /// How thick the solid is there, m: infinite above two cells.
    thickness: f64,
    /// The area it stands for, m².
    area: f64,
    triangle: usize,
}

/// The fewest and the most probes on a surface.
const PROBES: [f64; 2] = [2_000.0, 200_000.0];

/// Points spread over a surface, to find what a mesh with cells of a given size lost of it.
pub struct Coverage {
    index: SurfaceIndex,
    /// The piece of the surface that each triangle is in.
    piece: Vec<u32>,
    /// Its smooth faces.
    faces: Faces,
    /// How large the mesh's cells are at each triangle, m.
    size: Vec<f64>,
    probes: Vec<Probe>,
    /// Whether the surface goes round the fluid, so that the solid is outside it.
    round_the_fluid: bool,
}

impl Coverage {
    /// Points spread evenly over `tris`, about four to a cell; `size` gives the cells' size at a
    /// triangle, m.
    pub fn new(tris: &[[V3; 3]], size: impl Fn(usize) -> f64) -> Coverage {
        Coverage::on(tris, size, false)
    }

    /// The same for `tris` that go round the fluid, with the solid on their other side: a baffle is then a slit in the
    /// fluid. A triangle with the size 0, such as those of an opening, has no solid behind it.
    pub fn round_the_fluid(tris: &[[V3; 3]], size: impl Fn(usize) -> f64) -> Coverage {
        Coverage::on(tris, size, true)
    }

    fn on(tris: &[[V3; 3]], size: impl Fn(usize) -> f64, round_the_fluid: bool) -> Coverage {
        let shells = Shells::of(tris);
        let index = SurfaceIndex::from_shells(tris.to_vec(), &shells);
        let size: Vec<f64> = (0..tris.len()).map(size).collect();
        // the cells it takes to cover the triangles up to each of them
        let mut cells = 0.0;
        let covered: Vec<f64> = tris
            .iter()
            .enumerate()
            .map(|(i, t)| {
                if shells.side[i] != 0 && size[i] > 0.0 {
                    cells += 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0]))) / size[i].powi(2);
                }
                cells
            })
            .collect();
        let n = if cells > 0.0 && cells.is_finite() { (4.0 * cells).clamp(PROBES[0], PROBES[1]).ceil() } else { 0.0 };
        let on = |triangle: usize, u: f64, v: f64, area: f64| {
            let (t, h) = (&tris[triangle], size[triangle]);
            let at = add(t[0], add(scale(sub(t[1], t[0]), u), scale(sub(t[2], t[0]), v)));
            let normal = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let way = f64::from(shells.side[triangle]) * if round_the_fluid { 1.0 } else { -1.0 };
            let mut inwards = scale(normal, way / norm(normal));
            if shells.open[triangle] && !shells.outwards && index.inside(add(at, scale(inwards, STEP * h))) == round_the_fluid {
                inwards = scale(inwards, -1.0);
            }
            let thickness = index.first_hit(add(at, scale(inwards, STEP * h)), inwards, 2.0 * h).map_or(f64::INFINITY, |d| d + STEP * h);
            Probe { at, inwards, thickness, area, triangle }
        };
        let probe = |k: usize| {
            let upto = (k as f64 + 0.5) * cells / n;
            let triangle = covered.partition_point(|&c| c <= upto).min(tris.len() - 1);
            // the points of an additive recurrence fill a triangle evenly
            let part = |step: f64| (0.5 + (k + 1) as f64 * step).fract();
            let (u, v) = (part(0.754_877_666_246_692_7), part(0.569_840_290_998_053_2));
            let (u, v) = if u + v > 1.0 { (1.0 - u, 1.0 - v) } else { (u, v) };
            on(triangle, u, v, cells / n * size[triangle].powi(2))
        };
        let mut probes: Vec<Probe> = (0..n as usize).into_par_iter().map(probe).collect();
        // a piece so small that none of them is on it, as a bolt on a ship is, gets one of its own
        let piece = shells::pieces(tris);
        let seen: HashSet<u32> = probes.iter().map(|p| piece[p.triangle]).collect();
        let mut small: BTreeMap<u32, (f64, f64, usize)> = BTreeMap::new();
        for (i, t) in tris.iter().enumerate().filter(|(i, _)| shells.side[*i] != 0 && size[*i] > 0.0 && !seen.contains(&piece[*i])) {
            let area = 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])));
            let of = small.entry(piece[i]).or_insert((0.0, 0.0, i));
            of.0 += area;
            if area > of.1 {
                (of.1, of.2) = (area, i);
            }
        }
        probes.extend(small.into_values().filter(|s| s.1 > 0.0).map(|(area, _, i)| on(i, 1.0 / 3.0, 1.0 / 3.0, area)));
        // two volumes of fluid that overlap have no solid between them
        let probes = probes.into_par_iter().filter(|p| !round_the_fluid || !index.inside(add(p.at, scale(p.inwards, STEP * size[p.triangle])))).collect();
        Coverage { index, piece, faces: Faces::new(tris, TURN), size, probes, round_the_fluid }
    }

    /// The points that the solid has to hold: half-way through it from each point of the surface,
    /// one cell in at most.
    pub fn within(&self) -> Vec<V3> {
        self.probes.iter().map(|p| add(p.at, scale(p.inwards, (0.5 * p.thickness).min(self.size[p.triangle])))).collect()
    }

    /// The surface whose solid is not in the mesh, for each group that lost some. `in_flow` tells
    /// for each point of [`Coverage::within`] whether it is in the flow, `group` which group a
    /// triangle is in.
    pub fn lost(&self, in_flow: &[bool], group: impl Fn(usize) -> usize) -> Vec<Lost> {
        if !in_flow.contains(&true) {
            return vec![];
        }
        let all = || self.probes.iter().zip(in_flow.iter().copied());
        let shares = |of: &[u32]| {
            let mut areas: HashMap<u32, [f64; 2]> = HashMap::new();
            for (p, gone) in all() {
                let of = areas.entry(of[p.triangle]).or_default();
                of[0] += p.area;
                of[1] += if gone { p.area } else { 0.0 };
            }
            areas
        };
        let (areas, sides) = (shares(&self.piece), shares(&self.faces.of));
        let much = |piece: u32| areas[&piece][1] > SHARE * areas[&piece][0];
        // a side of something in one piece with the rest, as a blade on its shaft
        let side = |p: &Probe| {
            let f = self.faces.of[p.triangle];
            sides[&f][1] > SIDE * sides[&f][0] && self.faces.width[f as usize] > WIDE * self.size[p.triangle]
        };
        // the pieces of which little is gone, but some of that far from all that the mesh has
        let reach = REACH * self.probes.iter().map(|p| self.size[p.triangle]).fold(0.0, f64::max);
        let cell = |p: &Probe| p.at.map(|x| (x / reach).floor() as i64);
        let mut kept: HashMap<[i64; 3], Vec<V3>> = HashMap::new();
        for (p, _) in all().filter(|(_, gone)| !gone) {
            kept.entry(cell(p)).or_default().push(p.at);
        }
        let far = |p: &Probe| {
            let (c, r) = (cell(p), REACH * self.size[p.triangle]);
            !(0..27).any(|k| {
                let near = kept.get(&[c[0] + k % 3 - 1, c[1] + k / 3 % 3 - 1, c[2] + k / 9 - 1]);
                near.is_some_and(|v| v.iter().any(|&q| norm(sub(p.at, q)) < r))
            })
        };
        let some: Vec<&Probe> = all().filter(|(p, gone)| *gone && !much(self.piece[p.triangle])).map(|(p, _)| p).collect();
        let far: HashSet<u32> = some.par_iter().filter(|p| far(p)).map(|p| self.piece[p.triangle]).collect();

        let mut groups: BTreeMap<usize, (f64, Vec<&Probe>)> = BTreeMap::new();
        for (p, gone) in all() {
            let of = groups.entry(group(p.triangle)).or_default();
            of.0 += p.area;
            let piece = self.piece[p.triangle];
            if gone && (much(piece) || far.contains(&piece) || side(p)) {
                of.1.push(p);
            }
        }
        groups.into_iter().filter_map(|(group, (all, gone))| self.sum_up(group, all, gone)).collect()
    }

    fn sum_up(&self, group: usize, all: f64, gone: Vec<&Probe>) -> Option<Lost> {
        let area: f64 = gone.iter().map(|p| p.area).sum();
        if gone.is_empty() || area < WHOLE * all && gone.iter().map(|p| p.area / self.size[p.triangle].powi(2)).sum::<f64>() < FACES {
            return None;
        }
        let middle = gone.iter().fold([0.0; 3], |m, p| add(m, scale(p.at, p.area / area)));
        let at = gone.iter().min_by(|a, b| norm(sub(a.at, middle)).total_cmp(&norm(sub(b.at, middle))))?.at;
        // a surface with nothing behind it is a sheet
        let solid = |p: &Probe| self.round_the_fluid || self.index.inside(add(p.at, scale(p.inwards, STEP * self.size[p.triangle])));
        let thickness = |p: &&Probe| if solid(p) { p.thickness } else { 0.0 };
        let mut thick: Vec<(f64, f64)> = gone.par_iter().map(|p| (thickness(p), self.size[p.triangle])).collect();
        thick.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (thickness, size) = thick[thick.len() / 2];
        Some(Lost { group, area, share: area / all, at, thickness, size })
    }
}

/// How far from a surface a point is on one side of it for sure, in cells.
const STEP: f64 = 1e-3;

/// With more than this share of its surface gone the mesh has nothing of a group.
const WHOLE: f64 = 0.995;

/// Which of `points` are in a cell of `mesh`.
pub fn in_cells(mesh: &PolyMesh, points: &[V3]) -> Vec<bool> {
    let index = Bvh::new(points.iter().map(|&p| Aabb { lo: p, hi: p }).collect());
    let held: Vec<AtomicBool> = points.iter().map(|_| AtomicBool::new(false)).collect();
    let (corners, centres, areas, owner) = (mesh.points(), mesh.face_centres(), mesh.face_areas(), mesh.owner());
    (0..mesh.n_cells()).into_par_iter().for_each(|c| {
        let mut b = Aabb::EMPTY;
        for &f in mesh.cell_faces(c) {
            for &p in mesh.face(f) {
                b.grow(corners[p]);
            }
        }
        index.query_box(&b, |k| {
            let out = |&f: &usize| {
                let s = dot(sub(points[k], centres[f]), areas[f]);
                (if owner[f] == c { s } else { -s }) > 0.0
            };
            if !mesh.cell_faces(c).iter().any(out) {
                held[k].store(true, Ordering::Relaxed);
            }
        });
    });
    held.into_iter().map(AtomicBool::into_inner).collect()
}

/// The surface of one group whose solid is not in the mesh.
#[derive(Clone, Debug, PartialEq)]
pub struct Lost {
    pub group: usize,
    /// Its area, m², and its share of the group's surface.
    pub area: f64,
    pub share: f64,
    /// A point in the middle of it.
    pub at: V3,
    /// How thick the solid is there (the median), m, and how large the mesh's cells are.
    pub thickness: f64,
    pub size: f64,
}

impl Lost {
    /// Whether the mesh has nothing of the group.
    pub fn whole(&self) -> bool {
        self.share > WHOLE
    }

    /// In words, for a group called `name`. `fix` says what gives a solid of a thickness (m) cells.
    pub fn say(&self, name: &str, fix: impl Fn(f64) -> String) -> String {
        let length = |v: f64| match v {
            v if v >= 0.1 => format!("{v:.3} m"),
            v if v >= 1e-5 => format!("{:.2} mm", v * 1e3),
            v => format!("{:.3} µm", v * 1e6),
        };
        let share = if self.whole() {
            "is not in the mesh".into()
        } else {
            format!("has {:.*} % of its surface missing from the mesh", usize::from(self.share < 0.0995), 100.0 * self.share)
        };
        let at = self.at;
        let why = if self.thickness > 0.0 {
            format!(
                "It is {} thick there and the cells are {}, so the flow goes through it and its force is missing. {}, or leave it out if it does not matter",
                length(self.thickness),
                length(self.size),
                fix(self.thickness)
            )
        } else {
            "It is a sheet there, without thickness, so it keeps no flow out: give it a thickness in the CAD program".into()
        };
        format!("{name} {share} ({:.2e} m², around ({:.4}, {:.4}, {:.4}) m). {why}", self.area, at[0], at[1], at[2])
    }
}

/// A piece of a surface is lost when more than this share of it is. The outermost half cell of
/// anything and the last few cells before a sharp trailing edge always are.
const SHARE: f64 = 0.25;
/// Or where it reaches this many cells away from what the mesh has: a mast on a building.
const REACH: f64 = 5.0;
/// Or where more than this share of a smooth face of it is, which is at least [`WIDE`] cells wide: a blade on its shaft,
/// a baffle on the wall of a tank. The end of a blunt trailing edge is narrower.
const SIDE: f64 = 0.5;
const WIDE: f64 = 2.0;
/// Where a surface turns by more than this, degrees, one smooth face ends and the next begins.
const TURN: f64 = 40.0;
/// Less than this many cells' faces of a group is no loss worth a word, where the mesh has the rest of it.
const FACES: f64 = 4.0;

#[cfg(test)]
mod tests {
    use super::*;

    /// A box of twelve triangles that face outwards.
    fn cube(lo: V3, hi: V3) -> Vec<[V3; 3]> {
        let p = |i: usize| [0, 1, 2].map(|a| if i >> a & 1 == 1 { hi[a] } else { lo[a] });
        let quads = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
        quads.iter().flat_map(|q| [[p(q[0]), p(q[1]), p(q[2])], [p(q[0]), p(q[2]), p(q[3])]]).collect()
    }

    /// What a mesh of cubic cells of `h` loses of `tris`: a cell is solid when its centre is inside.
    fn lost_by_cells(tris: &[[V3; 3]], h: f64, group: impl Fn(usize) -> usize) -> Vec<Lost> {
        let c = Coverage::new(tris, |_| h);
        let in_flow: Vec<bool> = c.within().iter().map(|p| !c.index.inside(p.map(|x| ((x / h).floor() + 0.5) * h))).collect();
        c.lost(&in_flow, group)
    }

    #[test]
    fn points_cover_the_surface_and_know_the_solid_behind_it() {
        let c = Coverage::new(&cube([0.0; 3], [2.0, 1.0, 1.0]), |_| 0.05);
        let area: f64 = c.probes.iter().map(|p| p.area).sum();
        assert!((area - 10.0).abs() < 1e-9, "{area}");
        for (face, exact) in [(0, 1.0), (1, 2.0), (2, 2.0)] {
            let on: f64 = c.probes.iter().filter(|p| p.at[face] == 0.0).map(|p| p.area).sum();
            assert!((on / exact - 1.0).abs() < 0.01, "{on} against {exact}");
        }
        assert!(c.probes.iter().all(|p| p.thickness.is_infinite()));
        assert!(c.within().iter().zip(&c.probes).all(|(w, p)| (norm(sub(p.at, *w)) - 0.05).abs() < 1e-12 && c.index.inside(*w)));
        // a plate, wound inwards: as thick as it is, and the point half-way through
        let plate: Vec<[V3; 3]> = cube([0.0; 3], [1.0, 1.0, 0.02]).into_iter().map(|t| [t[0], t[2], t[1]]).collect();
        let c = Coverage::new(&plate, |_| 0.05);
        let across: Vec<(V3, &Probe)> = c.within().into_iter().zip(&c.probes).filter(|(_, p)| p.inwards[2] != 0.0).collect();
        assert!(across.len() > 1000 && across.iter().all(|(w, p)| (p.thickness - 0.02).abs() < 1e-6 && (w[2] - 0.01).abs() < 1e-6));
    }

    #[test]
    fn what_is_thinner_than_the_cells_is_lost() {
        // half a cell off the cells' centres, so no plate has one inside by luck
        let body = cube([0.0; 3], [1.0; 3]);
        assert!(lost_by_cells(&body, 0.05, |_| 0).is_empty());
        // a mast on it: a hundredth of the surface, but it stands far out
        let mast = cube([0.501, 0.501, 0.99], [0.521, 0.521, 2.0]);
        let both = [body.clone(), mast].concat();
        let l = lost_by_cells(&both, 0.05, |t| usize::from(t >= 12));
        assert_eq!(l.len(), 1);
        assert_eq!(l[0].group, 1);
        assert!(l[0].share > 0.98 && (l[0].area - 0.08).abs() < 0.004 && (l[0].thickness - 0.02).abs() < 1e-6 && (l[0].at[2] - 1.5).abs() < 0.1, "{l:?}");
        // in one group with the body it is lost all the same
        let l = lost_by_cells(&both, 0.05, |_| 0);
        assert!(l.len() == 1 && (l[0].share - 0.013).abs() < 0.002, "{l:?}");
        // a bolt on it is told too, however small it is, but not as a piece of what the mesh has
        for size in [0.02, 0.002] {
            let both = [body.clone(), cube([0.501, 0.501, 1.01], [0.501 + size, 0.501 + size, 1.01 + size])].concat();
            let l = lost_by_cells(&both, 0.05, |t| usize::from(t >= 12));
            assert!(l.len() == 1 && l[0].group == 1 && l[0].whole(), "{size}: {l:?}");
            assert!(lost_by_cells(&both, 0.05, |_| 0).is_empty(), "{size}");
        }
        // a mast that is wider than the cells is in the mesh
        let mast = cube([0.501, 0.501, 0.99], [0.561, 0.561, 2.0]);
        let l = lost_by_cells(&[body, mast].concat(), 0.05, |_| 0);
        assert!(l.is_empty(), "{l:?}");
        // a plate across the cells keeps some of them and lets the flow through between
        let tilted: Vec<[V3; 3]> = cube([0.0; 3], [1.0, 1.0, 0.03]).iter().map(|t| t.map(|v| [0.9 * v[0] - 0.436 * v[2], v[1], 0.436 * v[0] + 0.9 * v[2]])).collect();
        let l = lost_by_cells(&tilted, 0.05, |_| 0);
        assert!(l.len() == 1 && (0.3..0.6).contains(&l[0].share), "{l:?}");
        // a sheet has no solid behind it
        let l = lost_by_cells(&cube([0.0; 3], [1.0, 1.0, 0.02])[8..10], 0.05, |_| 0);
        assert!(l.len() == 1 && l[0].share > 0.99 && l[0].thickness == 0.0 && (l[0].area - 1.0).abs() < 1e-6, "{l:?}");
        // one solid inside another is no loss, and no surface of a part that runs into another
        let inner = [cube([0.0; 3], [1.0; 3]), cube([0.4; 3], [0.41, 0.6, 0.6])].concat();
        assert!(lost_by_cells(&inner, 0.05, |_| 0).is_empty());
    }

    /// What has the outline `p` in x and z, whose first points up to `body` make a convex shape and the others, with
    /// the two before them, another: `w` long in y, as one piece.
    fn bar(p: &[[f64; 2]], body: usize, w: f64) -> Vec<[V3; 3]> {
        let at = |i: usize, y: f64| [p[i][0], y, p[i][1]];
        let fan = |c: &[usize]| (1..c.len() - 1).map(|k| [c[0], c[k], c[k + 1]]).collect::<Vec<_>>();
        let first: Vec<usize> = (0..body).collect();
        let second: Vec<usize> = if p.len() > body { [body - 2].into_iter().chain(body..p.len()).chain([body - 1]).collect() } else { vec![] };
        let ends = [fan(&first), if second.is_empty() { vec![] } else { fan(&second) }].concat();
        // round the outline: the first shape's points, by way of the second's between its last two
        let round: Vec<usize> = (0..body - 1).chain(body..p.len()).chain([body - 1]).collect();
        let mut t: Vec<[V3; 3]> = ends.iter().flat_map(|c| [c.map(|i| at(i, 0.0)), [at(c[0], w), at(c[2], w), at(c[1], w)]]).collect();
        for (k, &i) in round.iter().enumerate() {
            let j = round[(k + 1) % round.len()];
            t.extend([[at(i, 0.0), at(i, w), at(j, w)], [at(i, 0.0), at(j, w), at(j, 0.0)]]);
        }
        t
    }

    #[test]
    fn a_fin_in_one_piece_with_its_body_is_lost_all_the_same() {
        // four cells high, so it is near what the mesh has, and an eighth of the surface
        let fin = |thick: f64| {
            let (a, b) = (0.5 - 0.5 * thick, 0.5 + 0.5 * thick);
            bar(&[[0.0, 0.3], [0.0, 0.0], [1.0, 0.0], [1.0, 0.3], [b, 0.3], [a, 0.3], [b, 0.5], [a, 0.5]], 6, 1.0)
        };
        assert_eq!(shells::pieces(&fin(0.02)).iter().max(), Some(&0));
        let l = lost_by_cells(&fin(0.02), 0.05, |_| 0);
        assert!(l.len() == 1 && (l[0].area - 0.4).abs() < 0.05 && (l[0].thickness - 0.02).abs() < 1e-6, "{l:?}");
        assert!(l[0].at[2] > 0.3 && (0.09..0.17).contains(&l[0].share), "{l:?}");
        assert!(lost_by_cells(&fin(0.12), 0.05, |_| 0).is_empty());
        // the end of a blunt trailing edge is a face of its own, and no loss
        let wedge = bar(&[[0.0, 0.45], [0.0, -0.45], [3.2, -0.003], [3.2, 0.003]], 4, 1.0);
        assert!(lost_by_cells(&wedge, 0.05, |_| 0).is_empty());
    }

    #[test]
    fn a_baffle_is_a_slit_in_the_fluid_round_it() {
        // a tank of fluid with a baffle down from its lid, by three volumes that overlap
        let tank = |thick: f64| {
            let (a, b) = (0.5 - 0.5 * thick, 0.5 + 0.5 * thick);
            [cube([0.0; 3], [1.0, 1.0, 0.8]), cube([0.0; 3], [a, 1.0, 1.0]), cube([b, 0.0, 0.0], [1.0; 3])].concat()
        };
        let lost = |tris: &[[V3; 3]], h: f64| {
            let c = Coverage::round_the_fluid(tris, |_| h);
            // a cell is fluid when its centre is, and so is what is left of a baffle that no centre is in
            let in_flow: Vec<bool> = c.within().iter().map(|p| c.index.inside(p.map(|x| ((x / h).floor() + 0.5) * h))).collect();
            c.lost(&in_flow, |_| 0)
        };
        let l = lost(&tank(0.02), 0.05);
        assert!(l.len() == 1 && (l[0].area - 0.4).abs() < 0.03 && (l[0].thickness - 0.02).abs() < 1e-6 && l[0].at[2] > 0.8, "{l:?}");
        assert!(lost(&tank(0.12), 0.05).is_empty());
    }

    #[test]
    fn a_sharp_edge_is_no_loss() {
        // a wedge, 16 degrees, 64 cells long: the last cells before its edge are too thin for them
        let (c, t, w) = (3.2, 3.2 * 8f64.to_radians().tan(), 1.0);
        let p = [[0.0, 0.0, -t], [0.0, 0.0, t], [c, 0.0, 0.0], [0.0, w, -t], [0.0, w, t], [c, w, 0.0]];
        let tris: Vec<[V3; 3]> = [[0, 2, 1], [3, 4, 5], [0, 1, 4], [0, 4, 3], [0, 3, 5], [0, 5, 2], [1, 2, 5], [1, 5, 4]].iter().map(|f| f.map(|i| p[i])).collect();
        assert!(lost_by_cells(&tris, 0.05, |_| 0).is_empty());
        assert!(!lost_by_cells(&tris, 0.4, |_| 0).is_empty());
    }

    #[test]
    fn points_in_cells() {
        let mesh = crate::block::BlockMesh::new([4, 3, 2], [0.0; 3], [4.0, 3.0, 2.0]).build().unwrap();
        let held = in_cells(&mesh, &[[0.5, 0.5, 0.5], [3.9, 2.9, 1.9], [4.1, 1.0, 1.0], [-0.1, 1.0, 1.0], [2.0, 1.5, 1.0]]);
        assert_eq!(held, [true, true, false, false, true]);
    }
}
