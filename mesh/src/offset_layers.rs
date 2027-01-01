// SPDX-License-Identifier: AGPL-3.0-or-later
//! Prism layers for the tetrahedral and polyhedral meshers, in the order STAR-CCM+ works in: the
//! part's surface is *inflated* by the thickness of the stack ([`inflate`]), the core is cut
//! against the inflated surface ([`crate::tetmesh`], then [`crate::polyhedral`]), and the stack is
//! extruded from the core's wall faces back to the part ([`extrude`]).
//!
//! [`crate::layers`] grows the stack into a mesh that is already cut against the part, so the
//! wall cell has to give it room. A wall cell of a cut mesh is thin (a polyhedral one is the dual
//! of one wall point, and the nodes next to the surface sit where the cut left them), so the
//! stack is thinned to fit: on the Rudolph part 98 % of the polyhedral wall faces carry under half
//! the planned thickness. Here the room is made first: the core starts where the stack ends, so a
//! stack has its whole thickness wherever the surface can be inflated by it, and no cell of the
//! core is rebuilt to make room.
//!
//! * **Inflating.** Every vertex of a part's surface moves out along its normal (the angle-
//!   weighted mean of the faces round it) by the stack's thickness, less where the part could not
//!   take it: where another surface stands in the way (a ray along the normal meets it, and the
//!   depth is 0.4 of the distance, so two facing walls leave the core room between them), where a
//!   triangle would turn over or collapse, and so that the depth changes by less than half a
//!   length along any edge (the layers' tilt stays under 27°). The inflated surface has the
//!   triangles of the part's, corner for corner.
//! * **Extruding.** A wall point of the core lies on the inflated surface. It stands over the
//!   point of the part with the same place in the same triangle (barycentric coordinates), and the
//!   stack's levels lie on the line between the two, at the stack's fractions. The prisms are the
//!   core's wall faces, triangles or the polygons of a polyhedral wall, extruded along those
//!   lines; they join the core's cells at the faces they stand on, so the mesh needs no merging.
//! * **Bare faces and caps.** A wall face whose stack would not stand (a sharp edge the cut
//!   chamfered, a feature thinner than a cell, a prism that would lean far or turn over) is left
//!   bare: it stays on the core's wall, the stacks next to it end in wall faces of their own, and
//!   [`extrude`] returns its centre. The wall would stand a stack's thickness off the part there,
//!   so the caller caps the inflation round those centres ([`Cap`]) and cuts again: the surface
//!   is inflated by a few percent of the stack at a bare face, and the stacks taper into it.
//! * **Keeping points.** A wall point the cut put a little off the inflated surface is moved onto
//!   it, which changes the cells round it. The points in `keep` are not moved: the stack stands
//!   under them where they are, so that a caller can spare cells the move would make bad.
//!
//! A surface that is not closed, a part that touches another or a side of the domain (its stack
//! would have to end there) and a surface that folds however little it is inflated give an
//! error, and the caller makes the layers with [`crate::layers`] instead.

use crate::build::{build, PatchSpec};
use crate::geom::{add, cross, dot, norm, scale, sub, V3};
use crate::layers::LayerReport;
use crate::search::{Aabb, Bvh};
use crate::snap::closest_on_triangle;
use crate::{MeshError, PolyMesh};
use rayon::prelude::*;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet};

/// A stack of prism layers: `layers` of them, the first `first` thick and each `ratio` times the
/// one below it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stack {
    pub layers: usize,
    pub first: f64,
    pub ratio: f64,
}

impl Stack {
    /// The thickness of the whole stack, m.
    pub fn total(&self) -> f64 {
        self.heights().last().copied().unwrap_or(0.0)
    }

    /// The height of each level above the wall, m: `layers + 1` values, 0 on the wall and the
    /// total on top.
    fn heights(&self) -> Vec<f64> {
        let mut h = vec![0.0];
        let mut t = self.first;
        for _ in 0..self.layers {
            h.push(h[h.len() - 1] + t);
            t *= self.ratio;
        }
        h
    }
}

/// What inflating did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct InflationReport {
    /// Vertices of the surfaces.
    pub vertices: usize,
    /// Vertices the surface could not be inflated by the whole stack at (a surface close ahead of
    /// it, a fold, or a neighbour that could not).
    pub limited: usize,
    /// The smallest share of the stack's thickness the surface was inflated by anywhere.
    pub min_share: f64,
    /// Passes it took to take out the folds.
    pub passes: usize,
}

/// The surfaces of the parts at the part and inflated, triangle for triangle.
#[derive(Clone, Debug)]
pub struct Inflation {
    /// Each surface's triangles as they were given.
    pub original: Vec<Vec<[V3; 3]>>,
    /// The same triangles (same order, same corners) moved out along the vertex normals.
    pub inflated: Vec<Vec<[V3; 3]>>,
    pub report: InflationReport,
}

/// The share of a triangle's original area an inflated one keeps at the least, and the cosine of
/// the angle its normal may turn through.
const MIN_AREA_RATIO: f64 = 0.2;
const MIN_NORMAL_COS: f64 = 0.5;
/// The share of the distance to a surface ahead that the inflation may take.
const AHEAD: f64 = 0.4;
/// How fast the depth may change along an edge, per length of the edge.
const DEPTH_SLOPE: f64 = 0.5;
/// How far a wall point of the core may be moved onto the inflated surface, as a share of the
/// height of the thinnest cell it is a corner of.
const MAX_MOVE: f64 = 0.4;

fn topology(why: &str) -> MeshError {
    MeshError::Topology(why.to_string())
}

/// The time `t` (> 0) at which the ray `o + t d` crosses triangle `tri`, if it does.
fn ray_hits(o: V3, d: V3, tri: &[V3; 3]) -> Option<f64> {
    let e1 = sub(tri[1], tri[0]);
    let e2 = sub(tri[2], tri[0]);
    let h = cross(d, e2);
    let det = dot(e1, h);
    if det.abs() <= 1e-14 * norm(e1) * norm(e2) {
        return None;
    }
    let inv = 1.0 / det;
    let s = sub(o, tri[0]);
    let u = dot(s, h) * inv;
    if !(0.0..=1.0).contains(&u) {
        return None;
    }
    let q = cross(s, e1);
    let v = dot(d, q) * inv;
    if v < 0.0 || u + v > 1.0 {
        return None;
    }
    let t = dot(e2, q) * inv;
    (t > 0.0).then_some(t)
}

/// A place where the stack is to be thinner than the surface could take: within `radius` of
/// `centre` the surface is inflated by at most `share` of the stack at the centre, rising in a
/// straight line to the whole stack at `radius`. [`extrude`] leaves wall faces bare where no
/// stack can stand, and the caller caps the inflation round them and cuts again, so that the
/// bare faces lie on the part and the stacks end gently.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cap {
    pub centre: V3,
    pub radius: f64,
    pub share: f64,
}

/// Inflate `surfaces` by `depth` (the stack's thickness) along their vertex normals. `solids`
/// lists which surfaces close one solid together (a part's named faces): a surface that is in
/// none of them is an error, and the surfaces of one solid share their vertices, so they move
/// together. `obstacles` are triangles of other surfaces (parts that get no layers) that a stack
/// must leave room before, and `caps` the places the stack is to be thinner at. The normals are
/// taken as the outward ones whichever way the triangles are wound.
pub fn inflate(surfaces: &[Vec<[V3; 3]>], solids: &[Vec<usize>], obstacles: &[[V3; 3]], caps: &[Cap], depth: f64) -> Result<Inflation, MeshError> {
    if !(depth > 0.0 && depth.is_finite()) {
        return Err(topology("the stack has no thickness"));
    }
    // the triangles a stack may meet: those of every surface, and the obstacles
    let all: Vec<[V3; 3]> = surfaces.iter().flatten().chain(obstacles).copied().collect();
    if surfaces.iter().all(|s| s.is_empty()) {
        return Err(topology("there is no surface to inflate"));
    }
    let bounds = Aabb::of_points(all.iter().flatten());
    let tol = 1e-7 * bounds.diagonal();
    let bvh = Bvh::new(all.iter().map(|t| Aabb::of_points(t.iter())).collect());
    let mut seen = vec![false; surfaces.len()];
    let mut inflated: Vec<Vec<[V3; 3]>> = surfaces.to_vec();
    let mut report = InflationReport { min_share: 1.0, ..Default::default() };
    for group in solids {
        for &s in group {
            if s >= surfaces.len() || std::mem::replace(&mut seen[s], true) {
                return Err(topology("a surface is in two solids or none"));
            }
        }
        inflate_solid(surfaces, group, &all, &bvh, tol, depth, caps, &mut inflated, &mut report)?;
    }
    if seen.iter().any(|s| !s) {
        return Err(topology("a surface to inflate is in no solid"));
    }
    Ok(Inflation { original: surfaces.to_vec(), inflated, report })
}

#[allow(clippy::too_many_arguments)]
fn inflate_solid(
    surfaces: &[Vec<[V3; 3]>],
    group: &[usize],
    all: &[[V3; 3]],
    bvh: &Bvh,
    tol: f64,
    depth: f64,
    caps: &[Cap],
    inflated: &mut [Vec<[V3; 3]>],
    report: &mut InflationReport,
) -> Result<(), MeshError> {
    // weld the corners of the solid's triangles into vertices
    let mut id_of: HashMap<[i64; 3], usize> = HashMap::new();
    let mut pos: Vec<V3> = vec![];
    let mut tri: Vec<[usize; 3]> = vec![];
    let mut at: Vec<(usize, usize)> = vec![];
    for &s in group {
        for (i, t) in surfaces[s].iter().enumerate() {
            let corners = t.map(|p| {
                let key = p.map(|v| (v / tol).round() as i64);
                *id_of.entry(key).or_insert_with(|| {
                    pos.push(p);
                    pos.len() - 1
                })
            });
            tri.push(corners);
            at.push((s, i));
        }
    }
    let nv = pos.len();
    let flat = |t: &[usize; 3]| t[0] == t[1] || t[1] == t[2] || t[0] == t[2];
    // the solid must be closed: every edge is shared by two triangles
    let mut edges: HashMap<(usize, usize), u32> = HashMap::new();
    for t in tri.iter().filter(|t| !flat(t)) {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *edges.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    if edges.values().any(|&n| n != 2) {
        return Err(topology("a surface to inflate is not closed"));
    }
    // the vertices at the other end of each vertex's edges: `ends[from[v]..from[v + 1]]`
    let mut from = vec![0usize; nv + 1];
    for &(u, v) in edges.keys() {
        from[u + 1] += 1;
        from[v + 1] += 1;
    }
    for v in 0..nv {
        from[v + 1] += from[v];
    }
    let (mut at_end, mut ends) = (from.clone(), vec![0usize; from[nv]]);
    for (u, v) in edges.into_keys() {
        ends[at_end[u]] = v;
        ends[at_end[v]] = u;
        at_end[u] += 1;
        at_end[v] += 1;
    }
    // the normals point out of the solid: the signed volume says which way it is wound
    let o = pos[0];
    let volume: f64 = tri.iter().map(|t| dot(sub(pos[t[0]], o), cross(sub(pos[t[1]], o), sub(pos[t[2]], o)))).sum();
    if volume == 0.0 || !volume.is_finite() {
        return Err(topology("a surface to inflate encloses no volume"));
    }
    let wind = volume.signum();
    // Triangles far smaller than the typical one (a sliver or a seam of a file written to a tenth
    // of a millimetre) have a normal that is noise: they weigh by their area against a tenth of the
    // median one, and take no part in telling a fold.
    let area = |t: &[usize; 3]| 0.5 * norm(cross(sub(pos[t[1]], pos[t[0]]), sub(pos[t[2]], pos[t[0]])));
    let mut areas: Vec<f64> = tri.iter().filter(|t| !flat(t)).map(area).collect();
    areas.sort_by(f64::total_cmp);
    let small = 0.1 * areas.get(areas.len() / 2).copied().unwrap_or(0.0);
    // vertex normals: the faces' normals weighted by their angle at the vertex
    let mut nrm = vec![[0.0; 3]; nv];
    let mut plain = vec![[0.0; 3]; nv];
    for t in tri.iter().filter(|t| !flat(t)) {
        let c = cross(sub(pos[t[1]], pos[t[0]]), sub(pos[t[2]], pos[t[0]]));
        let len = norm(c);
        if len == 0.0 {
            continue;
        }
        let nf = scale(c, wind / len);
        let size = if small > 0.0 { (0.5 * len / small).min(1.0) } else { 1.0 };
        for k in 0..3 {
            let (a, b, c) = (pos[t[k]], pos[t[(k + 1) % 3]], pos[t[(k + 2) % 3]]);
            let (u, v) = (sub(b, a), sub(c, a));
            let angle = (dot(u, v) / (norm(u) * norm(v))).clamp(-1.0, 1.0).acos();
            nrm[t[k]] = add(nrm[t[k]], scale(nf, angle * size));
            plain[t[k]] = add(plain[t[k]], scale(nf, angle));
        }
    }
    for (n, p) in nrm.iter_mut().zip(&plain) {
        // a vertex all of whose triangles are small takes them as they are
        let mut len = norm(*n);
        if len.is_nan() || len <= 1e-12 {
            *n = *p;
            len = norm(*n);
        }
        if len.is_nan() || len <= 0.0 {
            return Err(topology("a vertex of a surface to inflate has no normal"));
        }
        *n = scale(*n, 1.0 / len);
    }
    // the depth at each vertex: the whole stack, less where a surface stands ahead
    let reach = depth / AHEAD;
    let mut d: Vec<f64> = (0..nv)
        .into_par_iter()
        .map(|v| {
            let o = add(pos[v], scale(nrm[v], 1e-6 * depth));
            let mut hit = f64::INFINITY;
            bvh.query_ray(o, nrm[v], reach, |i| {
                let t = &all[i];
                // the triangles that meet at the vertex are not ahead of it
                if t.iter().any(|c| norm(sub(*c, pos[v])) <= 10.0 * tol) {
                    return;
                }
                if let Some(s) = ray_hits(o, nrm[v], t) {
                    hit = hit.min(s);
                }
            });
            depth.min(AHEAD * hit)
        })
        .collect();
    if !caps.is_empty() {
        d.par_iter_mut().enumerate().for_each(|(v, x)| {
            for c in caps {
                let r = norm(sub(pos[v], c.centre));
                if r < c.radius {
                    *x = x.min(depth * (c.share + (1.0 - c.share) * r / c.radius));
                }
            }
        });
    }
    // The shallowest vertex first, each lets its neighbours be a little deeper than itself at the most. Every vertex is then
    // right the first time it is taken, however many edges lie between it and the shallow place and whichever way they are
    // numbered. (Sweeps over all the edges, 200 at the most, did not reach the end of a fine surface, and stopped at another
    // place each time the mesh was made. Depths are never negative, so their bits sort as they do.)
    let slope = |d: &mut [f64]| {
        let most = |d: &[f64], v: usize, u: usize| d[v] + DEPTH_SLOPE * norm(sub(pos[u], pos[v]));
        let shallow = |v: &usize| ends[from[*v]..from[*v + 1]].iter().any(|&u| d[u] > most(d, *v, u));
        let mut next: BinaryHeap<Reverse<(u64, usize)>> = (0..nv).filter(shallow).map(|v| Reverse((d[v].to_bits(), v))).collect();
        while let Some(Reverse((depth, v))) = next.pop() {
            if depth != d[v].to_bits() {
                continue; // a neighbour has made it shallower since
            }
            for &u in &ends[from[v]..from[v + 1]] {
                let deepest = most(d, v, u);
                if d[u] > deepest {
                    d[u] = deepest;
                    next.push(Reverse((deepest.to_bits(), u)));
                }
            }
        }
    };
    slope(&mut d);
    // no triangle may turn over or collapse: the depth is taken from the vertices of those that do
    let moved = |d: &[f64]| -> Vec<V3> { (0..nv).map(|v| add(pos[v], scale(nrm[v], d[v]))).collect() };
    let folded = |p1: &[V3]| -> Vec<usize> {
        tri.iter()
            .enumerate()
            .filter(|(_, t)| !flat(t) && area(t) >= small)
            .filter(|(_, t)| {
                let c0 = cross(sub(pos[t[1]], pos[t[0]]), sub(pos[t[2]], pos[t[0]]));
                let c1 = cross(sub(p1[t[1]], p1[t[0]]), sub(p1[t[2]], p1[t[0]]));
                let (n0, n1) = (norm(c0), norm(c1));
                n1 < MIN_AREA_RATIO * n0 || dot(c0, c1) < MIN_NORMAL_COS * n0 * n1
            })
            .map(|(i, _)| i)
            .collect()
    };
    let mut passes = 0;
    loop {
        let bad = folded(&moved(&d));
        if bad.is_empty() {
            break;
        }
        if passes == 60 {
            return Err(topology("the surface folds when it is inflated, however little"));
        }
        for i in bad {
            for &v in &tri[i] {
                d[v] *= 0.7;
            }
        }
        slope(&mut d);
        passes += 1;
    }
    let p1 = moved(&d);
    for (t, &(s, i)) in tri.iter().zip(&at) {
        inflated[s][i] = [p1[t[0]], p1[t[1]], p1[t[2]]];
    }
    report.vertices += nv;
    report.limited += d.iter().filter(|&&x| x < 0.999 * depth).count();
    report.min_share = report.min_share.min(d.iter().copied().fold(f64::INFINITY, f64::min) / depth);
    report.passes += passes;
    Ok(())
}

/// The triangle of `tris` nearest to `q` (the first that has one within `r_max`, searching
/// outwards from `r`): its index and the nearest point of it.
fn nearest(bvh: &Bvh, tris: &[[V3; 3]], q: V3, mut r: f64, r_max: f64) -> Option<(usize, V3)> {
    loop {
        let bx = Aabb { lo: q.map(|v| v - r), hi: q.map(|v| v + r) };
        let mut best: Option<(usize, V3, f64)> = None;
        bvh.query_box(&bx, |i| {
            let c = closest_on_triangle(q, &tris[i]);
            let d = norm(sub(c, q));
            if d <= r && best.is_none_or(|b| d < b.2) {
                best = Some((i, c, d));
            }
        });
        if let Some((i, c, _)) = best {
            return Some((i, c));
        }
        if r >= r_max {
            return None;
        }
        r = (2.0 * r).min(r_max);
    }
}

/// The barycentric coordinates of `p` in triangle `t` (of the plane's point nearest to it).
fn barycentric(p: V3, t: &[V3; 3]) -> Option<[f64; 3]> {
    let (v0, v1, v2) = (sub(t[1], t[0]), sub(t[2], t[0]), sub(p, t[0]));
    let (d00, d01, d11, d20, d21) = (dot(v0, v0), dot(v0, v1), dot(v1, v1), dot(v2, v0), dot(v2, v1));
    let den = d00 * d11 - d01 * d01;
    if den.abs() <= 1e-24 * d00 * d11 {
        return None;
    }
    let v = (d11 * d20 - d01 * d21) / den;
    let w = (d00 * d21 - d01 * d20) / den;
    Some([1.0 - v - w, v, w])
}

/// What [`extrude`] made.
#[derive(Debug)]
pub struct Extruded {
    /// The core with the stacks standing on the part.
    pub mesh: PolyMesh,
    pub report: LayerReport,
    /// The centres of the wall faces left without a stack, on the core's wall: where the stack
    /// could not stand (a sharp edge the cut chamfered, a feature thinner than a cell), or that
    /// were asked to be left bare. Such a face stays on the core, and the stacks next to it end
    /// in a wall face of their own.
    pub bare: Vec<V3>,
    /// The core's wall faces that have a stack, in the order of their prisms: the cells after the
    /// core's, `layers` to each.
    pub stacked: Vec<usize>,
}

/// The area vector (twice the area, along the normal) of the polygon through `pts`.
fn area_vector(pts: &[V3]) -> V3 {
    let mut n = [0.0; 3];
    for i in 1..pts.len().saturating_sub(1) {
        n = add(n, cross(sub(pts[i], pts[0]), sub(pts[i + 1], pts[0])));
    }
    n
}

/// Extrude the stack under the wall faces of `core` on `patches`, back to the part: `core` was
/// cut against the surfaces of `inflation`, so its wall points lie on them (or a little off: a
/// point within a share of its cells' height is moved onto the surface; one further off, where
/// the cut chamfered a sharp edge, stays and the stack stands under it as it can). A wall face
/// whose stack would not stand (a corner with no part under it, a prism turned over or leaning
/// far, a stack collapsed) gets none and is returned in `bare`; the stacks next to it end in
/// wall faces of their own. The faces of `skip` (indices of faces of `core`) are left bare too, and
/// the points of `keep` (indices of points of `core`) are not moved onto the surface: the stack
/// stands under them where they are (a little thinner where the core's wall lies inside the
/// surface), for the cells round them that the move would make bad.
/// Returns the mesh with the stacks, the report of the layers and the bare faces.
pub fn extrude(core: &PolyMesh, inflation: &Inflation, patches: &[String], stack: &Stack, skip: &HashSet<usize>, keep: &HashSet<usize>) -> Result<Extruded, MeshError> {
    let n = stack.layers;
    let heights = stack.heights();
    let total = stack.total();
    if n == 0 || total.is_nan() || total <= 0.0 {
        return Err(topology("there is no stack to extrude"));
    }
    let layered: Vec<usize> = core.patches().iter().enumerate().filter(|(_, p)| patches.contains(&p.name)).map(|(i, _)| i).collect();
    let wall_faces: Vec<usize> = layered.iter().flat_map(|&i| core.patches()[i].faces()).collect();
    if wall_faces.is_empty() {
        return Err(topology("the core has no wall faces to put the layers on"));
    }
    // where each wall point stands over the part
    let orig: Vec<[V3; 3]> = inflation.original.iter().flatten().copied().collect();
    let infl: Vec<[V3; 3]> = inflation.inflated.iter().flatten().copied().collect();
    let bvh = Bvh::new(infl.iter().map(|t| Aabb::of_points(t.iter())).collect());
    let mut slot: HashMap<usize, usize> = HashMap::new();
    let mut wall_points: Vec<usize> = vec![];
    for &f in &wall_faces {
        for &p in core.face(f) {
            slot.entry(p).or_insert_with(|| {
                wall_points.push(p);
                wall_points.len() - 1
            });
        }
    }
    // how far a wall point may be moved onto the inflated surface: a share of the thinnest cell it
    // is a corner of (the point of a polyhedral wall lies a sagitta inside the surface)
    let volumes = core.cell_volumes();
    let mut room = vec![f64::INFINITY; wall_points.len()];
    for &f in &wall_faces {
        let h = volumes[core.owner()[f]] / norm(core.face_areas()[f]).max(1e-300);
        for p in core.face(f) {
            let r = &mut room[slot[p]];
            *r = r.min(h);
        }
    }
    // each wall point's place (where its stack ends on the wall) and base (where it stands on the part)
    let stands: Vec<Option<(V3, V3)>> = wall_points
        .par_iter()
        .enumerate()
        .map(|(s, &p)| {
            let q = core.points()[p];
            // (a quarter of the stack at the least: a thin cell does not make the point part of the part)
            let reach = (MAX_MOVE * room[s]).max(0.25 * total);
            // the nearest point of the inflated surface, however far (the chamfer a cut leaves on
            // a sharp edge has points that are not on the surface)
            let (i, c) = nearest(&bvh, &infl, q, (0.25 * total).min(reach), 4.0 * total)?;
            let b = barycentric(c, &infl[i])?;
            let o = &orig[i];
            let base = add(add(scale(o[0], b[0]), scale(o[1], b[1])), scale(o[2], b[2]));
            if norm(sub(c, q)) <= reach && !keep.contains(&p) {
                // a point the surface is a little off is moved onto it, and the stack stands under it
                return Some((c, base));
            }
            // a point further off stays where it is, if a stack stands under it that is not collapsed or leaning
            let (u, s) = (sub(c, base), sub(q, base));
            let (lu, ls) = (norm(u), norm(s));
            if lu <= 0.0 || ls <= 0.0 || dot(u, s) < 0.5 * lu * ls || dot(u, s) < 0.15 * lu * lu {
                return None;
            }
            Some((q, base))
        })
        .collect();
    let (top, base): (Vec<V3>, Vec<V3>) = wall_points.iter().zip(&stands).map(|(&p, s)| s.unwrap_or((core.points()[p], core.points()[p]))).unzip();
    // a wall face gets a stack when every corner has one standing and the prism is not twisted
    let fits = |ring: &[usize]| -> bool {
        let t: Vec<V3> = ring.iter().map(|p| top[slot[p]]).collect();
        let b: Vec<V3> = ring.iter().map(|p| base[slot[p]]).collect();
        let (nt, nb) = (area_vector(&t), area_vector(&b));
        let (lt, lb) = (norm(nt), norm(nb));
        // the base turned over against the wall, or a wall face with no area
        if lt.is_nan() || lb.is_nan() || lt <= 0.0 || lb <= 0.0 || dot(nt, nb) < 0.3 * lt * lb {
            return false;
        }
        let m = ring.len();
        let mut mean = 0.0;
        for i in 0..m {
            // the stack at this corner, from the part to the wall; the face's normal points into the part
            let u = sub(t[i], b[i]);
            let lu = norm(u);
            mean += lu;
            if dot(u, nt) > -0.3 * lu * lt {
                return false;
            }
            let j = (i + 1) % m;
            let (et, eb) = (norm(sub(t[i], t[j])), norm(sub(b[i], b[j])));
            if eb < 0.25 * et || eb > 4.0 * et {
                return false;
            }
        }
        mean / m as f64 >= 0.002 * total
    };
    let (mut no_point, mut no_prism) = (0, 0);
    let stacked: Vec<bool> = wall_faces
        .iter()
        .map(|&f| {
            let ring = core.face(f);
            if skip.contains(&f) {
                false
            } else if !ring.iter().all(|p| stands[slot[p]].is_some()) {
                no_point += 1;
                false
            } else if !fits(ring) {
                no_prism += 1;
                false
            } else {
                true
            }
        })
        .collect();
    // an edge of the wall that more than two wall faces have is a line where the surface touches
    // itself (the cut pinched a thin feature): no stack stands over a face on it
    let mut stacked = stacked;
    let mut on_edge: HashMap<(usize, usize), usize> = HashMap::new();
    for &f in &wall_faces {
        let ring = core.face(f);
        for i in 0..ring.len() {
            *on_edge.entry((ring[i].min(ring[(i + 1) % ring.len()]), ring[i].max(ring[(i + 1) % ring.len()]))).or_default() += 1;
        }
    }
    let mut no_line = 0;
    for (k, &f) in wall_faces.iter().enumerate() {
        let ring = core.face(f);
        if stacked[k] && (0..ring.len()).any(|i| on_edge[&(ring[i].min(ring[(i + 1) % ring.len()]), ring[i].max(ring[(i + 1) % ring.len()]))] > 2) {
            stacked[k] = false;
            no_line += 1;
        }
    }
    let n_stacked = stacked.iter().filter(|&&s| s).count();
    if std::env::var("FC_DBG_LEAN").is_ok() {
        let moved: Vec<f64> = wall_points.iter().enumerate().map(|(s, &p)| norm(sub(top[s], core.points()[p])) / total).collect();
        let over = |x: f64| moved.iter().filter(|&&m| m > x).count();
        eprintln!(
            "extrude: {} wall points, moved onto the inflated surface over 1 % of the stack {}, over 10 % {}, over 25 % {}; {} wall faces, {n_stacked} with a stack, {no_point} bare for a corner with no part under it, {no_prism} for the shape of the prism, {no_line} on a line where the surface touches itself",
            wall_points.len(),
            over(0.01),
            over(0.1),
            over(0.25),
            wall_faces.len()
        );
    }
    if n_stacked == 0 {
        return Err(topology("no stack stands on the core's wall"));
    }
    // the levels of the stack over each wall point a stack stands on: level `n` is the core's point
    // itself, moved onto the surface
    let np = core.n_points();
    let mut points: Vec<V3> = core.points().to_vec();
    let mut lev: Vec<Option<usize>> = vec![None; wall_points.len()];
    let mut n_lev = 0;
    for (k, &f) in wall_faces.iter().enumerate() {
        if stacked[k] {
            for p in core.face(f) {
                let s = slot[p];
                if lev[s].is_none() {
                    lev[s] = Some(n_lev);
                    n_lev += 1;
                }
            }
        }
    }
    points.resize(np + n_lev * n, [0.0; 3]);
    let mut depth = vec![0.0; wall_points.len()];
    for (s, &p) in wall_points.iter().enumerate() {
        let Some(j) = lev[s] else { continue };
        let (q, b) = (top[s], base[s]);
        points[p] = q;
        depth[s] = norm(sub(q, b));
        for (k, h) in heights[..n].iter().enumerate() {
            points[np + j * n + k] = add(b, scale(sub(q, b), h / total));
        }
    }
    let level = |s: usize, k: usize, p: usize| if k == n { p } else { np + lev[s].expect("a point of a stack has levels") * n + k };
    // cells: the core's, and the prisms over each wall face with a stack
    let mut cells: Vec<Vec<Vec<usize>>> = Vec::with_capacity(core.n_cells() + n_stacked * n);
    for c in 0..core.n_cells() {
        cells.push(core.cell_faces(c).iter().map(|&f| core.face(f).to_vec()).collect());
    }
    for (k, &f) in wall_faces.iter().enumerate() {
        if !stacked[k] {
            continue;
        }
        let ring = core.face(f);
        let at: Vec<usize> = ring.iter().map(|p| slot[p]).collect();
        let m = ring.len();
        for l in 0..n {
            let mut faces: Vec<Vec<usize>> = Vec::with_capacity(m + 2);
            faces.push((0..m).map(|i| level(at[i], l, ring[i])).collect());
            faces.push((0..m).map(|i| level(at[i], l + 1, ring[i])).collect());
            for i in 0..m {
                let j = (i + 1) % m;
                faces.push(vec![level(at[i], l, ring[i]), level(at[j], l, ring[j]), level(at[j], l + 1, ring[j]), level(at[i], l + 1, ring[i])]);
            }
            cells.push(faces);
        }
    }
    // the patches: the core's, with the wall faces with a stack now on the part, the wall faces
    // without one as they were, and the sides of a stack that ends at such a face on the wall
    let key = |pts: &[usize]| {
        let mut k = pts.to_vec();
        k.sort_unstable();
        k
    };
    let mut patch_of: HashMap<Vec<usize>, usize> = HashMap::new();
    for (i, p) in core.patches().iter().enumerate() {
        if !layered.contains(&i) {
            for f in p.faces() {
                patch_of.insert(key(core.face(f)), i);
            }
        }
    }
    let ekey = |a: usize, b: usize| (a.min(b), a.max(b));
    let mut edge_faces: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (k, &f) in wall_faces.iter().enumerate() {
        let ring = core.face(f);
        for i in 0..ring.len() {
            edge_faces.entry(ekey(ring[i], ring[(i + 1) % ring.len()])).or_default().push(k);
        }
    }
    for (k, &f) in wall_faces.iter().enumerate() {
        let patch = core.patch_of_face(f).ok_or_else(|| topology("a wall face is on no patch"))?;
        let ring = core.face(f);
        if !stacked[k] {
            patch_of.insert(key(ring), patch);
            continue;
        }
        let bottom: Vec<usize> = ring.iter().map(|p| level(slot[p], 0, *p)).collect();
        patch_of.insert(key(&bottom), patch);
        // a side of the stack over an edge shared with a wall face that has none is a wall face
        let m = ring.len();
        for i in 0..m {
            let j = (i + 1) % m;
            let next = edge_faces[&ekey(ring[i], ring[j])].iter().filter(|&&o| o != k).collect::<Vec<_>>();
            if let [&o] = next[..] {
                if !stacked[o] {
                    for l in 0..n {
                        let side =
                            [level(slot[&ring[i]], l, ring[i]), level(slot[&ring[j]], l, ring[j]), level(slot[&ring[j]], l + 1, ring[j]), level(slot[&ring[i]], l + 1, ring[i])];
                        patch_of.insert(key(&side), patch);
                    }
                }
            }
        }
    }
    let specs: Vec<PatchSpec> = core.patches().iter().map(|p| PatchSpec::new(p.name.clone(), p.kind)).collect();
    let mut unmatched = 0usize;
    let mesh = build(points, &cells, &specs, |face, _| match patch_of.get(&key(face)) {
        Some(&i) => i,
        None => {
            unmatched += 1;
            0
        }
    })?;
    if unmatched > 0 {
        return Err(topology("the stack has faces on no patch: it reaches the edge of its wall (a part that touches another or a side of the domain)"));
    }
    let share = |s: usize| depth[s] / total;
    let stacked_faces = || wall_faces.iter().enumerate().filter(|(k, _)| stacked[*k]).map(|(_, &f)| f);
    let thin_faces = stacked_faces()
        .filter(|&f| {
            let ring = core.face(f);
            ring.iter().map(|p| share(slot[p])).sum::<f64>() < 0.5 * ring.len() as f64
        })
        .count();
    // the last layer over the height of the core's cell above it (its volume over its wall face)
    let last = heights[n] - heights[n - 1];
    let min_last_to_cell = stacked_faces()
        .map(|f| {
            let ring = core.face(f);
            let mean = ring.iter().map(|p| share(slot[p])).sum::<f64>() / ring.len() as f64;
            let above = volumes[core.owner()[f]] / norm(core.face_areas()[f]).max(1e-300);
            mean * last / above.max(1e-300)
        })
        .fold(f64::INFINITY, f64::min);
    let depths: Vec<f64> = (0..wall_points.len()).filter(|&s| lev[s].is_some()).map(|s| depth[s]).collect();
    let bare: Vec<V3> = wall_faces
        .iter()
        .enumerate()
        .filter(|(k, _)| !stacked[*k])
        .map(|(_, &f)| {
            let ring = core.face(f);
            scale(ring.iter().fold([0.0; 3], |a, &p| add(a, core.points()[p])), 1.0 / ring.len() as f64)
        })
        .collect();
    let report = LayerReport {
        layers: n,
        prism_cells: n * n_stacked,
        thickness: total,
        // a wall point whose stack is under 0.9 of the plan (the polygons of a polyhedral wall lie a
        // sagitta inside the inflated surface, so the plan is kept to a few percent only)
        thinned_points: depths.iter().filter(|&&x| x < 0.9 * total).count(),
        min_share: depths.iter().copied().fold(f64::INFINITY, f64::min) / total,
        thin_faces,
        thin_widths: vec![],
        min_last_to_cell,
        handoff: None,
        unlayered_faces: bare.len(),
        past_limit: None,
    };
    let stacked: Vec<usize> = stacked_faces().collect();
    Ok(Extruded { mesh, report, bare, stacked })
}
