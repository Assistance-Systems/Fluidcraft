//! Local surface cell sizes of the automated mesh from the part's own shape: where the surface
//! curves tightly ("Surface Curvature" in STAR-CCM+, the curvature size function in Fluent) and
//! where two surfaces face each other across a narrow gap ("Surface Proximity", the proximity
//! size function), estimated from the STL triangles.
//!
//! * Curvature: across each edge shared by two triangles whose normals turn by an angle θ (below
//!   [`FEATURE`], a sharper edge is a corner, not a curve), the radius is about the distance
//!   between the triangles' middles (taken across the edge) over θ; the cell size is a circle
//!   of that radius divided by the points per circle asked for.
//! * Proximity: a ray from each triangle's middle along its outward normal; the first triangle
//!   it meets that faces back at it, within the reach where a gap could matter, gives the gap
//!   width, and the cell size is the width over the cells per gap asked for.
//!
//! Each size is kept within `floor` (the minimum surface size) and `coarse` (the plain surface
//! size): a triangle that needs no finer cells than `coarse` keeps `coarse`.

use fluidcraft_mesh::search::{Aabb, Bvh};
use fluidcraft_mesh::V3;
use std::collections::HashMap;

/// Edges whose triangles turn by more than this (60°) are corners, which curvature leaves to the
/// snapping, not curves.
pub const FEATURE: f64 = 1.047;

/// What local refinement is asked for.
#[derive(Clone, Copy, Debug)]
pub struct LocalAsk {
    /// Points per circle, when curvature refinement is on.
    pub points: Option<f64>,
    /// Cells across a gap, when gap refinement is on.
    pub cells: Option<f64>,
    /// The surface cell size, m: the coarsest a surface cell gets.
    pub coarse: f64,
    /// The minimum surface size, m: the finest it gets.
    pub floor: f64,
    /// The triangles are wound with their normals into the fluid, as those around a fluid inside the
    /// parts are. Otherwise the fluid is outside the body that each part's triangles enclose.
    pub wound: bool,
}

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn len(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: V3) -> Option<V3> {
    let l = len(a);
    (l.is_finite() && l > 0.0).then(|| [a[0] / l, a[1] / l, a[2] / l])
}
fn middle(t: &[V3; 3]) -> V3 {
    [0, 1, 2].map(|k| (t[0][k] + t[1][k] + t[2][k]) / 3.0)
}

/// The part a surface name "Part/Face" belongs to.
fn part_of(n: &str) -> &str {
    n.split_once('/').map_or(n, |(p, _)| p)
}

/// The outward unit normal of each triangle (`None` for a degenerate one); the normals of each
/// part (all faces named for it together) are turned round when its triangles enclose a negative
/// volume, so the estimate does not depend on how the STL was wound. Those `wound` with their
/// normals into the fluid already stay as they are.
fn normals(parts: &[(String, Vec<[V3; 3]>)], wound: bool) -> Vec<Vec<Option<V3>>> {
    let mut volume: HashMap<&str, f64> = HashMap::new();
    for (name, tris) in parts {
        let v: f64 = tris.iter().map(|t| dot(t[0], cross(t[1], t[2])) / 6.0).sum();
        *volume.entry(part_of(name)).or_default() += v;
    }
    parts
        .iter()
        .map(|(name, tris)| {
            let flip = if !wound && volume[part_of(name)] < 0.0 { -1.0 } else { 1.0 };
            tris.iter().map(|t| unit(cross(sub(t[1], t[0]), sub(t[2], t[0]))).map(|n| n.map(|c| c * flip))).collect()
        })
        .collect()
}

/// Curvature: the finest cell size each triangle of `tris` asks for (`f64::INFINITY` for none).
fn curvature(tris: &[[V3; 3]], normal: &[Option<V3>], points: f64, tol: f64) -> Vec<f64> {
    let key = |p: V3| [0, 1, 2].map(|k| (p[k] / tol).round() as i64);
    let mut edges: HashMap<([i64; 3], [i64; 3]), Vec<usize>> = HashMap::new();
    for (i, t) in tris.iter().enumerate() {
        for e in 0..3 {
            let (a, b) = (key(t[e]), key(t[(e + 1) % 3]));
            if a != b {
                edges.entry(if a < b { (a, b) } else { (b, a) }).or_default().push(i);
            }
        }
    }
    let mut out = vec![f64::INFINITY; tris.len()];
    for (_, sharing) in edges {
        let [i, j] = sharing[..] else { continue };
        let (Some(ni), Some(nj)) = (normal[i], normal[j]) else { continue };
        let theta = dot(ni, nj).clamp(-1.0, 1.0).acos();
        if !(1e-3..=FEATURE).contains(&theta) {
            continue;
        }
        // the shared edge's direction: the one both triangles have in common
        let shared: Vec<V3> = tris[i].iter().filter(|p| tris[j].iter().any(|q| key(**p) == key(*q))).copied().collect();
        let [p, q] = shared[..] else { continue };
        let Some(e) = unit(sub(q, p)) else { continue };
        let d = sub(middle(&tris[j]), middle(&tris[i]));
        let across = len(sub(d, [0, 1, 2].map(|k| e[k] * dot(d, e))));
        let h = 2.0 * std::f64::consts::PI * (across / theta) / points;
        out[i] = out[i].min(h);
        out[j] = out[j].min(h);
    }
    out
}

/// The cell size each triangle of each part is to get, `coarse` or finer: one list per part, in
/// the order of its triangles.
pub fn local_sizes(parts: &[(String, Vec<[V3; 3]>)], ask: &LocalAsk) -> Vec<Vec<f64>> {
    let mut sizes: Vec<Vec<f64>> = parts.iter().map(|(_, t)| vec![ask.coarse; t.len()]).collect();
    if ask.points.is_none() && ask.cells.is_none() {
        return sizes;
    }
    let all = || parts.iter().flat_map(|(_, t)| t.iter().flatten());
    let bb = Aabb::of_points(all());
    let tol = (1e-7 * bb.diagonal()).max(1e-12);
    let normal = normals(parts, ask.wound);
    let mut want: Vec<Vec<f64>> = parts.iter().map(|(_, t)| vec![f64::INFINITY; t.len()]).collect();
    if let Some(points) = ask.points {
        for (k, (_, tris)) in parts.iter().enumerate() {
            want[k] = curvature(tris, &normal[k], points, tol);
        }
    }
    if let Some(cells) = ask.cells {
        // every triangle of every part, to find what faces what
        let flat: Vec<(usize, usize)> = parts.iter().enumerate().flat_map(|(k, (_, t))| (0..t.len()).map(move |i| (k, i))).collect();
        let bvh = Bvh::new(flat.iter().map(|&(k, i)| Aabb::of_points(parts[k].1[i].iter())).collect());
        // beyond this a gap needs no cells finer than the surface size
        let reach = cells * ask.coarse;
        for (k, (_, tris)) in parts.iter().enumerate() {
            for (i, t) in tris.iter().enumerate() {
                let Some(n) = normal[k][i] else { continue };
                let o = middle(t);
                let end = [0, 1, 2].map(|a| o[a] + n[a] * reach);
                let mut near = Aabb::of_points([&o, &end]).inflate(tol);
                near.grow(o);
                let mut best = f64::INFINITY;
                bvh.query_box(&near, |f| {
                    let (k2, i2) = flat[f];
                    let Some(n2) = normal[k2][i2] else { return };
                    if dot(n, n2) > -0.5 {
                        return;
                    }
                    if let Some(s) = ray_hit(o, n, &parts[k2].1[i2]) {
                        if s > 10.0 * tol && s <= reach {
                            best = best.min(s);
                        }
                    }
                });
                want[k][i] = want[k][i].min(best / cells);
            }
        }
    }
    for (k, w) in want.iter().enumerate() {
        for (i, h) in w.iter().enumerate() {
            if h.is_finite() {
                sizes[k][i] = h.clamp(ask.floor.min(ask.coarse), ask.coarse);
            }
        }
    }
    sizes
}

/// The distance along the ray from `o` along `d` to triangle `t`, when it hits it.
fn ray_hit(o: V3, d: V3, t: &[V3; 3]) -> Option<f64> {
    let (e1, e2) = (sub(t[1], t[0]), sub(t[2], t[0]));
    let p = cross(d, e2);
    let det = dot(e1, p);
    if det.abs() < 1e-18 {
        return None;
    }
    let s = sub(o, t[0]);
    let u = dot(s, p) / det;
    let q = cross(s, e1);
    let v = dot(d, q) / det;
    (u >= 0.0 && v >= 0.0 && u + v <= 1.0).then(|| dot(e2, q) / det).filter(|s| *s > 0.0)
}

/// Group the triangles of one part by the surface cell size they get, halving `coarse` in steps:
/// `(size, triangle indices)` for every size finer than `coarse`, finest last.
pub fn bins(sizes: &[f64], coarse: f64, floor: f64) -> Vec<(f64, Vec<usize>)> {
    let mut by: std::collections::BTreeMap<i32, Vec<usize>> = Default::default();
    for (i, &h) in sizes.iter().enumerate() {
        if h < coarse * 0.999 {
            let j = ((coarse / h).log2() - 1e-9).ceil().clamp(1.0, 6.0) as i32;
            by.entry(j).or_default().push(i);
        }
    }
    by.into_iter().map(|(j, t)| ((coarse / 2f64.powi(j)).max(floor.min(coarse)), t)).collect()
}
