// SPDX-License-Identifier: AGPL-3.0-or-later
//! Tetrahedral meshes cut out along the surface of a body.
//!
//! The octree of [`crate::octree`] gives a lattice of tetrahedra that covers the whole domain
//! ([`crate::octree::bcc_lattice`]). The body is then cut out of it the way an isosurface is
//! cut out of a scalar field (marching tetrahedra), with the signed distance to the body as the
//! field, in these steps:
//!
//! 1. **Signed distance at the nodes.** Nodes that lie within one edge length of the surface
//!    ("near" nodes) get their distance and closest surface point from the triangles; the others
//!    take the sign of a near node they share an edge with, since an edge shorter than a node's
//!    distance cannot cross the surface.
//! 2. **Warping.** A node whose edge to a node on the other side of the surface is crossed
//!    closer than `warp` of its length moves along that edge to the crossing, so it lies on the
//!    surface and none of its edges are cut. This keeps the cut points away from the nodes, so no
//!    sliver is made by a cut next to a node. It is the vertex warping of Labelle and Shewchuk's
//!    isosurface stuffing (ACM Trans. Graphics 26(3), 2007), on this lattice. (Moving the node to
//!    the closest point of the surface instead, or moving the cut nodes there, tilts the tetrahedra
//!    around them into slivers: it was tried first and left 300 bad tetrahedra on a reindeer.)
//! 3. **Cutting.** An edge between a node outside and one inside gets a cut node where the edge
//!    crosses the triangles of the body. The part of every tetrahedron on the outside is a convex
//!    polytope of at most six nodes, cut into tetrahedra by *pulling*:
//!    the cone from the node with the lowest number over the faces that do not contain it, each
//!    face fanned from its own lowest node. Two tetrahedra that share a face cut it into the same
//!    triangles, so the mesh conforms, and no cut needs a decision about its neighbours.
//! 4. The faces that belong to one tetrahedron only are the boundary: those on a side of the
//!    domain are that side's patch, the others are the body's, named for the nearest surface.
//!
//! 5. **Smoothing.** The few tetrahedra the cut leaves flat (a node close to the plane of three
//!    nodes on the surface) are straightened by [`crate::optimise::improve`], which moves the nodes
//!    that are not on the surface.
//!
//! Thin parts (thinner than the lattice) that no edge crosses twice are not seen, as with any cell
//! size: the surface size and the curvature and gap refinement of the plan are what resolve them.

use crate::build::{build, PatchSpec};
use crate::geom::{add, cross, dot, norm, scale, sub, V3};
use crate::octree::{bcc_lattice, solid_triangles, OctreeSpec};
use crate::progress::{Progress, Stage};
use crate::optimise::TetCentre;
use crate::search::{Aabb, Bvh, SurfaceIndex};
use crate::snap::closest_on_triangle;
use crate::{MeshError, PatchKind, PolyMesh};
use rayon::prelude::*;
use std::collections::VecDeque;

/// How the cut is made.
#[derive(Clone, Copy, Debug)]
pub struct TetOptions {
    /// A node moves onto the surface when an edge from it is crossed within this fraction of its
    /// length (0 for never; below 0.5).
    pub warp: f64,
    /// Sweeps of [`crate::optimise::improve`] over the faces above [`SMOOTH_LIMIT`] degrees of
    /// non-orthogonality (0 for none).
    pub smooth: usize,
    /// Where the smoothing takes a tetrahedron's centre: [`TetCentre::Centroid`] for tetrahedra
    /// that are made into a polyhedral mesh (its points are at their centroids), the mesh's own
    /// rule for tetrahedra that are the cells.
    pub centres: TetCentre,
}

/// The non-orthogonality (degrees) the smoothing brings the faces below, where it can.
pub const SMOOTH_LIMIT: f64 = 60.0;

impl Default for TetOptions {
    fn default() -> TetOptions {
        TetOptions { warp: 0.3, smooth: 30, centres: TetCentre::Mesh }
    }
}

/// What the cut did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TetReport {
    /// Tetrahedra of the lattice before the cut.
    pub lattice_tets: usize,
    /// Tetrahedra of the mesh.
    pub tets: usize,
    /// Nodes moved onto the surface.
    pub warped: usize,
    /// Nodes made on edges the surface crosses.
    pub cuts: usize,
    /// Tetrahedra whose volume is nearly zero.
    pub flat: usize,
    /// Tetrahedra of the lattice the warping turned inside out (the node moved through the
    /// opposite face).
    pub inverted: usize,
    /// Cut positions found from the distances to the surface, not from where a triangle crosses
    /// the edge (a surface that is open or crosses itself, or an edge that grazes it).
    pub guessed: usize,
    /// What the smoothing did.
    pub smoothing: crate::optimise::OptimiseReport,
}

/// A tetrahedral mesh of the domain with the bodies cut out.
#[derive(Debug)]
pub struct TetMesh {
    pub mesh: PolyMesh,
    /// Number of lattice cells (octree leaves) of each size.
    pub sizes: Vec<(V3, usize)>,
    pub report: TetReport,
    pub warnings: Vec<String>,
}

/// The triangles of the bodies, for the distance to them and for telling whether a point is in one.
struct Bodies {
    tris: Vec<[V3; 3]>,
    /// The body surface (patch) of each triangle.
    part: Vec<usize>,
    bvh: Bvh,
    solids: Vec<SurfaceIndex>,
}

impl Bodies {
    /// The distance to the nearest triangle within `r` of `p`, its closest point and body.
    fn nearest(&self, p: V3, r: f64) -> Option<(f64, V3, usize)> {
        let q = Aabb { lo: [p[0] - r, p[1] - r, p[2] - r], hi: [p[0] + r, p[1] + r, p[2] + r] };
        let mut best: Option<(f64, V3, usize)> = None;
        self.bvh.query_box(&q, |i| {
            let c = closest_on_triangle(p, &self.tris[i]);
            let d = norm(sub(c, p));
            if d <= r && best.is_none_or(|b| d < b.0) {
                best = Some((d, c, self.part[i]));
            }
        });
        best
    }

    fn inside(&self, p: V3) -> bool {
        self.solids.iter().any(|s| s.inside(p))
    }

    /// Where the segment from `a` to `b` crosses the triangles: the fractions of its length of
    /// the first and of the last crossing.
    fn crossings(&self, a: V3, b: V3) -> Option<(f64, f64)> {
        let pad = 1e-9 * norm(sub(b, a));
        let q = Aabb {
            lo: [a[0].min(b[0]) - pad, a[1].min(b[1]) - pad, a[2].min(b[2]) - pad],
            hi: [a[0].max(b[0]) + pad, a[1].max(b[1]) + pad, a[2].max(b[2]) + pad],
        };
        let (mut first, mut last) = (f64::INFINITY, f64::NEG_INFINITY);
        self.bvh.query_box(&q, |i| {
            if let Some(t) = segment_hits(a, b, &self.tris[i]) {
                first = first.min(t);
                last = last.max(t);
            }
        });
        first.is_finite().then_some((first, last))
    }
}

/// The fraction of the segment from `a` to `b` at which it crosses triangle `t`, if it does (the
/// Möller–Trumbore test, a hair of slack at the edges of the triangle so a segment through an
/// edge is seen by both of its triangles).
fn segment_hits(a: V3, b: V3, t: &[V3; 3]) -> Option<f64> {
    let d = sub(b, a);
    let e1 = sub(t[1], t[0]);
    let e2 = sub(t[2], t[0]);
    let h = cross(d, e2);
    let det = dot(e1, h);
    if det.abs() <= 1e-14 * norm(e1) * norm(e2) * norm(d) {
        return None;
    }
    let inv = 1.0 / det;
    let s = sub(a, t[0]);
    let u = dot(s, h) * inv;
    const EPS: f64 = 1e-9;
    if !(-EPS..=1.0 + EPS).contains(&u) {
        return None;
    }
    let q = cross(s, e1);
    let v = dot(d, q) * inv;
    if v < -EPS || u + v > 1.0 + EPS {
        return None;
    }
    let f = dot(e2, q) * inv;
    (-EPS..=1.0 + EPS).contains(&f).then(|| f.clamp(0.0, 1.0))
}

/// Mesh the domain of `spec` with tetrahedra, the bodies of `spec` (its surfaces that remove
/// what is inside them) cut out.
pub fn generate(spec: &OctreeSpec, opts: &TetOptions) -> Result<TetMesh, MeshError> {
    generate_with(spec, opts, &Progress::NONE)
}

/// [`generate`], reporting to `progress` and stopping when it is cancelled.
pub fn generate_with(spec: &OctreeSpec, opts: &TetOptions, progress: &Progress) -> Result<TetMesh, MeshError> {
    let lattice = bcc_lattice(spec, progress)?;
    progress.at(Stage::Refine, 0.9);
    let mut x = lattice.points;
    let lat_tets = lattice.tets;
    let n = x.len();
    let mut report = TetReport { lattice_tets: lat_tets.len(), ..Default::default() };

    let bodies_spec: Vec<&crate::octree::Surface> = spec.surfaces.iter().filter(|s| s.remove_inside).collect();
    let mut tris = Vec::new();
    let mut part = Vec::new();
    for (k, s) in bodies_spec.iter().enumerate() {
        for t in &s.triangles {
            tris.push(*t);
            part.push(k);
        }
    }
    let bodies = Bodies {
        bvh: Bvh::new(tris.iter().map(|t| Aabb::of_points(t.iter())).collect()),
        solids: solid_triangles(spec).into_iter().map(|t| SurfaceIndex::from_triangles(t, None)).collect(),
        tris,
        part,
    };

    // the edges of the lattice, once each, sorted, and the nodes' neighbours
    let key = |a: usize, b: usize| ((a.min(b) as u64) << 32) | a.max(b) as u64;
    let mut edges: Vec<u64> = Vec::with_capacity(lat_tets.len() * 6);
    for t in &lat_tets {
        for i in 0..4 {
            for j in i + 1..4 {
                edges.push(key(t[i], t[j]));
            }
        }
    }
    edges.par_sort_unstable();
    edges.dedup();
    let ends = |e: u64| ((e >> 32) as usize, (e & 0xffff_ffff) as usize);
    let mut degree = vec![0usize; n + 1];
    let mut lmax = vec![0.0f64; n];
    for &e in &edges {
        let (a, b) = ends(e);
        degree[a + 1] += 1;
        degree[b + 1] += 1;
        let l = norm(sub(x[a], x[b]));
        lmax[a] = lmax[a].max(l);
        lmax[b] = lmax[b].max(l);
    }
    for i in 0..n {
        degree[i + 1] += degree[i];
    }
    let mut fill = degree.clone();
    let mut nbr = vec![0u32; degree[n]];
    for &e in &edges {
        let (a, b) = ends(e);
        nbr[fill[a]] = b as u32;
        fill[a] += 1;
        nbr[fill[b]] = a as u32;
        fill[b] += 1;
    }
    progress.check()?;

    // signed distance of the near nodes; the sign of the others follows from their neighbours
    let near: Vec<Option<(f64, V3, usize)>> = (0..n).into_par_iter().map(|i| bodies.nearest(x[i], lmax[i] * 1.0001)).collect();
    let mut sign = vec![0i8; n];
    let signs: Vec<i8> = (0..n)
        .into_par_iter()
        .map(|i| match near[i] {
            Some(_) => {
                if bodies.inside(x[i]) {
                    -1
                } else {
                    1
                }
            }
            None => 0,
        })
        .collect();
    let mut queue: VecDeque<usize> = VecDeque::new();
    for i in 0..n {
        if signs[i] != 0 {
            sign[i] = signs[i];
            queue.push_back(i);
        }
    }
    let spread = |sign: &mut Vec<i8>, queue: &mut VecDeque<usize>| {
        while let Some(i) = queue.pop_front() {
            for &j in &nbr[degree[i]..degree[i + 1]] {
                let j = j as usize;
                if sign[j] == 0 {
                    sign[j] = sign[i];
                    queue.push_back(j);
                }
            }
        }
    };
    spread(&mut sign, &mut queue);
    // a part of the lattice no near node touches: all of it is on one side
    for i in 0..n {
        if sign[i] == 0 {
            sign[i] = if bodies.inside(x[i]) { -1 } else { 1 };
            queue.push_back(i);
            spread(&mut sign, &mut queue);
        }
    }
    progress.at(Stage::Snap, 0.3);

    // nodes on a side of the domain stay in its plane
    let tol: V3 = [0, 1, 2].map(|a| 1e-9 * (spec.max[a] - spec.min[a]));
    let on_side = |p: V3| -> u8 {
        let mut s = 0u8;
        for a in 0..3 {
            if (p[a] - spec.min[a]).abs() < tol[a] {
                s |= 1 << (2 * a);
            }
            if (p[a] - spec.max[a]).abs() < tol[a] {
                s |= 1 << (2 * a + 1);
            }
        }
        s
    };
    let side: Vec<u8> = x.iter().map(|&p| on_side(p)).collect();

    // a node on a side of the domain and on a part's surface, with the part on the domain's side
    // of it (a part resting on the floor, its face flat on it): only the part is round the node
    // inside the domain, and the node is inside. Left on the surface, the wall would reach the
    // floor at the nearest node, up to half a cell off
    let mut covered = vec![false; n];
    for i in 0..n {
        if side[i] != 0 && near[i].is_some_and(|(d, _, _)| d < 1e-12 * lmax[i]) {
            let mut inward = [0.0; 3];
            for (a, v) in inward.iter_mut().enumerate() {
                *v = f64::from(side[i] >> (2 * a) & 1) - f64::from(side[i] >> (2 * a + 1) & 1);
            }
            let probe = add(x[i], scale(inward, 1e-6 * lmax[i] / norm(inward).max(1.0)));
            if bodies.inside(probe) {
                sign[i] = -1;
                covered[i] = true;
            }
        }
    }

    // where the surface crosses every edge that has a node outside and one inside, as fractions
    // of the edge from its outside node to the first and to the last crossing
    let crossed: Vec<usize> = (0..edges.len())
        .filter(|&k| {
            let (a, b) = ends(edges[k]);
            sign[a] != sign[b]
        })
        .collect();
    let outside_first = |k: usize| {
        let (a, b) = ends(edges[k]);
        if sign[a] > 0 {
            (a, b)
        } else {
            (b, a)
        }
    };
    let guessed = std::sync::atomic::AtomicUsize::new(0);
    let hit: Vec<(f64, f64)> = crossed
        .par_iter()
        .map(|&k| {
            let (p, m) = outside_first(k);
            bodies.crossings(x[p], x[m]).unwrap_or_else(|| {
                // no triangle found on the segment: the zero of the interpolated distance
                guessed.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let t = match (near[p], near[m]) {
                    (Some((dp, _, _)), Some((dm, _, _))) => dp / (dp + dm).max(1e-300),
                    _ => 0.5,
                };
                (t, t)
            })
        })
        .collect();
    report.guessed = guessed.into_inner();
    let along = |x: &[V3], p: usize, m: usize, t: f64| add(x[p], scale(sub(x[m], x[p]), t));

    // warping: a node moves along its edge to the crossing when the crossing is near it
    let in_side = |a: usize, b: usize| side[a] & side[b] == side[a];
    let lattice_x = x.clone();
    let mut state: Vec<i8> = sign.clone();
    let mut warp_to: Vec<Option<(f64, V3)>> = vec![None; n];
    if opts.warp > 0.0 {
        for (&k, &(tf, tl)) in crossed.iter().zip(&hit) {
            let (p, m) = outside_first(k);
            let len = norm(sub(x[p], x[m]));
            // a node on a side of the domain moves only along an edge that lies in that side
            if tf < opts.warp && in_side(p, m) && warp_to[p].is_none_or(|w| tf * len < w.0) {
                warp_to[p] = Some((tf * len, along(&x, p, m, tf)));
            }
            if 1.0 - tl < opts.warp && in_side(m, p) && warp_to[m].is_none_or(|w| (1.0 - tl) * len < w.0) {
                warp_to[m] = Some(((1.0 - tl) * len, along(&x, p, m, tl)));
            }
        }
    }
    for i in 0..n {
        // (a covered node is inside, and moves onto the surface like the others, when it is near it)
        let on_surface = !covered[i] && near[i].is_some_and(|(d, _, _)| d < 1e-12 * lmax[i]);
        if on_surface || warp_to[i].is_some() {
            if let (false, Some((_, at))) = (on_surface, warp_to[i]) {
                x[i] = at;
            }
            state[i] = 0;
            report.warped += 1;
        }
    }

    // a warp must not turn a tetrahedron of the lattice inside out (one that is inside a part, all
    // its nodes inside or on the surface, is cut away and does not matter)
    report.inverted = lat_tets.par_iter().filter(|t| t.iter().any(|&i| state[i] > 0) && volume(&lattice_x, t) * volume(&x, t) < 0.0).count();
    drop(lattice_x);

    // the cut nodes, one on every edge between a node outside and a node inside
    let mut cut_of = vec![u32::MAX; edges.len()];
    let mut cut_nodes = 0usize;
    let first_cut = x.len();
    for (&k, &(tf, _)) in crossed.iter().zip(&hit) {
        let (p, m) = outside_first(k);
        if state[p] * state[m] != -1 {
            continue;
        }
        cut_of[k] = (first_cut + cut_nodes) as u32;
        cut_nodes += 1;
        let at = along(&x, p, m, tf);
        x.push(at);
    }
    report.cuts = cut_nodes;
    progress.at(Stage::Snap, 0.7);

    // the outside part of every tetrahedron, as tetrahedra
    let edge_cut = |a: usize, b: usize| -> usize {
        let k = edges.binary_search(&key(a, b)).expect("an edge of the lattice");
        cut_of[k] as usize
    };
    let mut tets: Vec<[usize; 4]> = Vec::with_capacity(lat_tets.len());
    for (ti, t) in lat_tets.iter().enumerate() {
        if ti % 65536 == 0 {
            progress.check()?;
        }
        let s = [state[t[0]], state[t[1]], state[t[2]], state[t[3]]];
        let np = s.iter().filter(|&&v| v > 0).count();
        let nm = s.iter().filter(|&&v| v < 0).count();
        if np == 0 {
            continue;
        }
        if nm == 0 {
            tets.push(*t);
            continue;
        }
        pull_cut(t, &s, &edge_cut, &mut tets);
    }
    progress.at(Stage::Snap, 0.9);
    if tets.is_empty() {
        return Err(MeshError::Topology(
            "every cell of the domain is inside a part: the part is larger than the domain, or its size is in the wrong unit (a size in mm read as m)".into(),
        ));
    }

    // orient them, and set aside the flat ones' count
    let mut flat = 0;
    for t in &mut tets {
        let v = volume(&x, t);
        let scale_ = {
            let mut l: f64 = 0.0;
            for i in 0..4 {
                for j in i + 1..4 {
                    l = l.max(norm(sub(x[t[i]], x[t[j]])));
                }
            }
            l * l * l
        };
        if v < 0.0 {
            t.swap(0, 1);
        }
        if v.abs() < 1e-9 * scale_ {
            flat += 1;
        }
    }
    report.flat = flat;
    report.tets = tets.len();

    // the mesh: the nodes the tetrahedra use, the patches of the domain's sides and of the bodies
    let mut new_id = vec![usize::MAX; x.len()];
    let mut points: Vec<V3> = Vec::new();
    for t in &tets {
        for &p in t {
            if new_id[p] == usize::MAX {
                new_id[p] = points.len();
                points.push(x[p]);
            }
        }
    }
    let cells: Vec<Vec<Vec<usize>>> = tets
        .iter()
        .map(|t| {
            let q = [new_id[t[0]], new_id[t[1]], new_id[t[2]], new_id[t[3]]];
            vec![vec![q[1], q[2], q[3]], vec![q[0], q[3], q[2]], vec![q[0], q[1], q[3]], vec![q[0], q[2], q[1]]]
        })
        .collect();
    let mut patches: Vec<PatchSpec> = Vec::new();
    for s in ["domain/x-", "domain/x+", "domain/y-", "domain/y+", "domain/z-", "domain/z+"] {
        patches.push(PatchSpec::new(s, PatchKind::Patch));
    }
    let first_body = patches.len();
    for s in &bodies_spec {
        patches.push(PatchSpec::new(s.name.clone(), PatchKind::Wall));
    }
    let mesh = build(points, &cells, &patches, |_, pts| {
        let c = scale(pts.iter().fold([0.0; 3], |s, &p| add(s, p)), 1.0 / pts.len() as f64);
        for a in 0..3 {
            for (plane, k) in [(spec.min[a], 0), (spec.max[a], 1)] {
                if pts.iter().all(|p| (p[a] - plane).abs() < tol[a]) {
                    return 2 * a + k;
                }
            }
        }
        if bodies_spec.len() <= 1 {
            return first_body;
        }
        let r0 = pts.iter().map(|&p| norm(sub(p, c))).fold(0.0, f64::max).max(1e-12);
        let mut r = 2.0 * r0;
        loop {
            if let Some((_, _, k)) = bodies.nearest(c, r) {
                return first_body + k;
            }
            if r > 1e12 {
                return first_body;
            }
            r *= 4.0;
        }
    })?;
    progress.at(Stage::Snap, 0.95);
    let mesh = if opts.smooth > 0 {
        let (mesh, smoothing) = crate::optimise::improve_with(&mesh, SMOOTH_LIMIT, opts.smooth, opts.centres);
        report.smoothing = smoothing;
        mesh
    } else {
        mesh
    };
    // what the cut did, in words, and whether every part is in the mesh
    let mut warnings = lattice.warnings;
    if report.inverted > 0 {
        warnings.push(format!(
            "the warping turned {} tetrahedra of the lattice inside out: cells next to the surface may overlap",
            report.inverted
        ));
    }
    if report.guessed * 100 > crossed.len().max(1) {
        warnings.push(format!(
            "{} of the {} places where a part's surface crosses the lattice were found from the distances, not from the triangles: is the surface open, or does it cross itself?",
            report.guessed,
            crossed.len()
        ));
    }
    let mut missing: Vec<&str> = Vec::new();
    for (k, body) in bodies_spec.iter().enumerate() {
        let patch = &mesh.patches()[first_body + k];
        if patch.len == 0 {
            missing.push(&body.name);
            continue;
        }
        let surface: f64 = body.triangles.iter().map(|t| 0.5 * norm(cross(sub(t[1], t[0]), sub(t[2], t[0])))).sum();
        let wall: f64 = patch.faces().map(|f| norm(mesh.face_areas()[f])).sum();
        if surface > 0.0 && !(0.4 * surface..=2.5 * surface).contains(&wall) {
            warnings.push(format!(
                "the wall of {} has {:.3e} m² in the mesh against {:.3e} m² in the part's surface: check the mesh at the part",
                body.name, wall, surface
            ));
        }
    }
    if !bodies_spec.is_empty() && missing.len() == bodies_spec.len() {
        return Err(MeshError::Topology(format!(
            "no cell of the mesh touches {}: the part is smaller than the cells around it, outside the domain, or its size is in the wrong unit",
            missing.join(", ")
        )));
    }
    for name in missing {
        warnings.push(format!("{name} is not in the mesh: it is smaller than the cells around it, or outside the domain, so it has no wall"));
    }
    Ok(TetMesh { mesh, sizes: lattice.sizes, report, warnings })
}

/// Signed volume of a tetrahedron (positive when its fourth node lies on the side of the triangle
/// of the first three that their right-hand normal points to).
fn volume(x: &[V3], t: &[usize; 4]) -> f64 {
    let (a, b, c, d) = (x[t[0]], x[t[1]], x[t[2]], x[t[3]]);
    dot(cross(sub(b, a), sub(c, a)), sub(d, a)) / 6.0
}

/// The part of tetrahedron `t` that is outside, `s` its nodes' states (1 outside, −1 inside, 0
/// on the surface), as tetrahedra pushed to `out`. The tetrahedron has nodes of both sides.
fn pull_cut(t: &[usize; 4], s: &[i8; 4], cut: &dyn Fn(usize, usize) -> usize, out: &mut Vec<[usize; 4]>) {
    // the faces of the polytope: each face of the tetrahedron clipped to the outside, then the cut
    let mut faces: Vec<Vec<usize>> = Vec::with_capacity(5);
    for tri in [[1usize, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]] {
        let mut poly: Vec<usize> = Vec::with_capacity(4);
        for k in 0..3 {
            let (u, v) = (tri[k], tri[(k + 1) % 3]);
            if s[u] >= 0 {
                poly.push(t[u]);
            }
            if s[u] * s[v] == -1 {
                poly.push(cut(t[u], t[v]));
            }
        }
        if poly.len() >= 3 {
            faces.push(poly);
        }
    }
    // the cut face: the cut nodes and the nodes on the surface
    let plus: Vec<usize> = (0..4).filter(|&i| s[i] > 0).collect();
    let minus: Vec<usize> = (0..4).filter(|&i| s[i] < 0).collect();
    let mut face: Vec<usize> = Vec::with_capacity(4);
    if plus.len() == 2 && minus.len() == 2 {
        // around the four crossed edges: P0 M0, P0 M1, P1 M1, P1 M0
        for (p, m) in [(plus[0], minus[0]), (plus[0], minus[1]), (plus[1], minus[1]), (plus[1], minus[0])] {
            face.push(cut(t[p], t[m]));
        }
    } else {
        for &p in &plus {
            for &m in &minus {
                face.push(cut(t[p], t[m]));
            }
        }
        for i in 0..4 {
            if s[i] == 0 {
                face.push(t[i]);
            }
        }
    }
    faces.push(face);
    pull(&faces, out);
}

/// The pulling triangulation of a convex polytope given by its faces: the lowest node is joined to
/// the triangles of the faces that do not contain it, each face fanned from its own lowest node.
fn pull(faces: &[Vec<usize>], out: &mut Vec<[usize; 4]>) {
    let v = faces.iter().flatten().copied().min().expect("a polytope has nodes");
    for f in faces {
        if f.contains(&v) {
            continue;
        }
        let m = f.iter().position(|&p| p == *f.iter().min().unwrap()).unwrap();
        let k = f.len();
        for i in 1..k - 1 {
            out.push([v, f[m], f[(m + i) % k], f[(m + i + 1) % k]]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::implicit::triangulate;
    use crate::octree::{RefinementSphere, Surface};

    fn sphere_spec(base: f64, size: f64, radius: f64) -> OctreeSpec {
        let mut spec = OctreeSpec::new([-1.0; 3], [1.0; 3], base);
        let tris = triangulate(&|p| norm(p) - radius, [-radius * 1.2; 3], [radius * 1.2; 3], radius / 24.0);
        spec.surfaces.push(Surface { name: "Ball".into(), triangles: tris, size: Some(size), remove_inside: true });
        spec
    }

    #[test]
    fn the_lattice_of_a_refined_octree_fills_the_domain_and_conforms() {
        let mut spec = OctreeSpec::new([0.0; 3], [1.0; 3], 0.25);
        spec.spheres.push(RefinementSphere { centre: [0.3, 0.4, 0.5], radius: 0.15, size: 0.0625 });
        let lat = bcc_lattice(&spec, &Progress::NONE).unwrap();
        let x = &lat.points;
        let vol: f64 = lat.tets.iter().map(|t| volume(x, t).abs()).sum();
        assert!((vol - 1.0).abs() < 1e-9, "{vol}");
        assert!(lat.tets.iter().all(|t| volume(x, t).abs() > 1e-12));
        // every face is shared by two tetrahedra or lies on the domain's boundary
        let cells: Vec<Vec<Vec<usize>>> = lat
            .tets
            .iter()
            .map(|t| vec![vec![t[1], t[2], t[3]], vec![t[0], t[3], t[2]], vec![t[0], t[1], t[3]], vec![t[0], t[2], t[1]]])
            .collect();
        let patches = [PatchSpec::new("all", PatchKind::Patch)];
        let m = build(x.clone(), &cells, &patches, |_, _| 0).unwrap();
        let area: f64 = m.face_areas()[m.n_internal_faces()..].iter().map(|&a| norm(a)).sum();
        assert!((area - 6.0).abs() < 1e-9, "{area}");
    }

    #[test]
    fn the_lattice_fills_a_domain_with_flat_band_cells_next_to_cubic_ones() {
        // flat cells (fine in z, coarse in x and y) next to refined cubes: a leaf has the same
        // neighbour across several rectangles of one face, which must make one interface
        use crate::octree::FreeSurfaceBand;
        let mut spec = OctreeSpec::new([0.0; 3], [1.0; 3], 0.25);
        spec.band = Some(FreeSurfaceBand { z: 0.5, half_thickness: 0.1, dz: 0.03125, dx: 0.125, horizontal: Some([0.25, 0.25, 0.75, 0.75]), wave_height: 0.0 });
        spec.band_flat_outside = true;
        spec.spheres.push(RefinementSphere { centre: [0.3, 0.5, 0.5], radius: 0.12, size: 0.0625 });
        let lat = bcc_lattice(&spec, &Progress::NONE).unwrap();
        let x = &lat.points;
        let vol: f64 = lat.tets.iter().map(|t| volume(x, t).abs()).sum();
        assert!((vol - 1.0).abs() < 1e-9, "{vol}");
        assert!(lat.tets.iter().all(|t| volume(x, t).abs() > 1e-12), "flat tets");
        assert!(lat.sizes.len() > 3, "{:?}", lat.sizes);
        let cells: Vec<Vec<Vec<usize>>> = lat
            .tets
            .iter()
            .map(|t| vec![vec![t[1], t[2], t[3]], vec![t[0], t[3], t[2]], vec![t[0], t[1], t[3]], vec![t[0], t[2], t[1]]])
            .collect();
        let m = build(x.clone(), &cells, &[PatchSpec::new("all", PatchKind::Patch)], |_, _| 0).unwrap();
        let area: f64 = m.face_areas()[m.n_internal_faces()..].iter().map(|&a| norm(a)).sum();
        assert!((area - 6.0).abs() < 1e-9, "{area}");
    }

    #[test]
    fn a_sphere_is_cut_out_with_the_right_volume_and_area() {
        let spec = sphere_spec(0.25, 0.04, 0.3);
        let tm = generate(&spec, &TetOptions::default()).unwrap();
        let m = &tm.mesh;
        let ball = 4.0 / 3.0 * std::f64::consts::PI * 0.3f64.powi(3);
        let vol = m.volume();
        println!("{:?}", tm.report);
        assert!((8.0 - ball - vol).abs() / ball < 0.03, "{vol}");
        assert!(m.cell_volumes().iter().all(|&v| v > 0.0));
        let wall = m.patch("Ball").unwrap();
        let area: f64 = wall.faces().map(|f| norm(m.face_areas()[f])).sum();
        let exact = 4.0 * std::f64::consts::PI * 0.09;
        assert!((area - exact).abs() / exact < 0.03, "{area} {exact}");
        let q = crate::quality::check(m);
        println!("tets {} nonorth {:.1} skew {:.2} bad {}", m.n_cells(), q.max_non_orthogonality, q.max_skewness, q.n_bad_cells);
        // closed cells with volume, no warp through a neighbour, and nothing to warn about
        assert!(q.ok(), "{q:?}");
        assert_eq!(tm.report.inverted, 0, "{:?}", tm.report);
        assert!(tm.report.guessed * 100 <= tm.report.cuts.max(1), "{:?}", tm.report);
        assert!(tm.warnings.is_empty(), "{:?}", tm.warnings);
    }

    #[test]
    fn a_part_larger_than_the_domain_is_an_error_that_says_so() {
        // the whole domain lies inside a ball of radius 5
        let spec = sphere_spec(0.5, 0.5, 5.0);
        let e = generate(&spec, &TetOptions::default()).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("inside a part") && e.contains("unit"), "{e:?}");
    }

    #[test]
    fn a_part_smaller_than_the_cells_is_an_error_when_it_is_alone_and_a_warning_beside_another() {
        let speck = |c: V3, r: f64| Surface {
            name: "Speck".into(),
            triangles: triangulate(&|p| norm(sub(p, c)) - r, c.map(|v| v - 1.2 * r), c.map(|v| v + 1.2 * r), r / 6.0),
            size: Some(0.5),
            remove_inside: true,
        };
        // a speck inside one lattice cell: no edge crosses it
        let mut spec = OctreeSpec::new([-1.0; 3], [1.0; 3], 0.5);
        spec.surfaces.push(speck([0.11, 0.07, 0.05], 0.01));
        let e = generate(&spec, &TetOptions::default()).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(e.contains("no cell of the mesh touches Speck") && e.contains("smaller than the cells"), "{e:?}");
        // beside a ball that is cut out, it is named, and the ball is meshed
        let mut spec = sphere_spec(0.5, 0.1, 0.3);
        spec.surfaces.push(speck([0.61, 0.57, 0.55], 0.01));
        let tm = generate(&spec, &TetOptions::default()).unwrap();
        assert!(tm.warnings.iter().any(|w| w.starts_with("Speck is not in the mesh")), "{:?}", tm.warnings);
        assert!(tm.mesh.patch("Ball").is_some_and(|p| p.len > 0));
    }

    #[test]
    fn the_dual_of_the_cut_sphere_is_a_polyhedral_mesh() {
        let spec = sphere_spec(0.25, 0.04, 0.3);
        let tm = generate(&spec, &TetOptions::default()).unwrap();
        let d = crate::polyhedral::dual(&tm.mesh).unwrap();
        let ball = 4.0 / 3.0 * std::f64::consts::PI * 0.3f64.powi(3);
        assert!((8.0 - ball - d.volume()).abs() / ball < 0.03, "{}", d.volume());
        assert!(d.cell_volumes().iter().all(|&v| v > 0.0));
        let q = crate::quality::check(&d);
        let hist = d.face_count_histogram();
        let total: usize = hist.iter().map(|h| h.1).sum();
        let mean = hist.iter().map(|h| h.0 * h.1).sum::<usize>() as f64 / total as f64;
        println!("cells {} mean faces {:.1} nonorth {:.1} skew {:.2} bad {}", d.n_cells(), mean, q.max_non_orthogonality, q.max_skewness, q.n_bad_cells);
        println!("hist {:?}", hist);
        // the cells are closed, and are polyhedra: nothing of the tetrahedra is left
        assert!(q.ok(), "{q:?}");
        assert!(mean > 10.0 && hist.iter().all(|&(faces, _)| faces != 4), "{hist:?}");
    }
}
