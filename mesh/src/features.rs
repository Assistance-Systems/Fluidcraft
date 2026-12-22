//! Sharp edges of a triangulated surface (feature lines), for putting wall points on them.
//!
//! An edge shared by exactly two triangles whose normals differ by more than the feature angle
//! is a feature edge. Where a line ends, three or more meet, or one bends sharply there is a
//! corner. Edges with one triangle (a hole) or three or more (parts that overlap or touch in a
//! dirty STL) are not features: they say nothing about where the surface turns.

use crate::geom::{cross, dot, norm, scale, sub};
use crate::search::{Aabb, Bvh};
use crate::V3;
use std::collections::{BTreeMap, HashMap};

/// The sharp edges of one surface.
pub struct FeatureLines {
    segs: Vec<[V3; 2]>,
    /// The length of the chain of connected edges each segment belongs to, m.
    chain: Vec<f64>,
    bvh: Bvh,
    /// Where a line ends, three or more meet, or one bends by more than [`CORNER_TURN`]: the
    /// corner and the length of the chain of edges it belongs to, m.
    pub corners: Vec<(V3, f64)>,
}

/// A line that turns by more than this, degrees, at a vertex has a corner there.
const CORNER_TURN: f64 = 30.0;

/// Gives vertices that coincide to a billionth of the surface's size one number.
struct Weld {
    quantum: f64,
    ids: HashMap<[i64; 3], usize>,
    verts: Vec<V3>,
}

impl Weld {
    fn new(diagonal: f64) -> Weld {
        Weld { quantum: diagonal * 1e-9, ids: HashMap::new(), verts: Vec::new() }
    }

    fn id(&mut self, v: V3) -> usize {
        let q = self.quantum;
        let key = [(v[0] / q).round() as i64, (v[1] / q).round() as i64, (v[2] / q).round() as i64];
        let verts = &mut self.verts;
        *self.ids.entry(key).or_insert_with(|| {
            verts.push(v);
            verts.len() - 1
        })
    }
}

/// The point of segment `a`-`b` nearest to `p`.
pub fn closest_on_segment(p: V3, a: V3, b: V3) -> V3 {
    let ab = sub(b, a);
    let l2 = dot(ab, ab);
    if l2 <= 0.0 {
        return a;
    }
    let t = (dot(sub(p, a), ab) / l2).clamp(0.0, 1.0);
    [a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]]
}

impl FeatureLines {
    /// No lines at all.
    pub fn none() -> FeatureLines {
        FeatureLines { segs: Vec::new(), chain: Vec::new(), bvh: Bvh::new(Vec::new()), corners: Vec::new() }
    }

    /// The edges of `tris` where the surface turns by more than `angle_deg` degrees.
    pub fn new(tris: &[[V3; 3]], angle_deg: f64) -> FeatureLines {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for v in tris.iter().flatten() {
            for k in 0..3 {
                lo[k] = lo[k].min(v[k]);
                hi[k] = hi[k].max(v[k]);
            }
        }
        let diagonal = norm(sub(hi, lo));
        if !(diagonal.is_finite() && diagonal > 0.0) || angle_deg <= 0.0 {
            return FeatureLines::none();
        }
        let mut weld = Weld::new(diagonal);
        let mut edges: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        let mut normals: Vec<V3> = Vec::with_capacity(tris.len());
        for (i, t) in tris.iter().enumerate() {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let l = norm(n);
            normals.push(if l > 0.0 { scale(n, 1.0 / l) } else { [0.0; 3] });
            let v = [weld.id(t[0]), weld.id(t[1]), weld.id(t[2])];
            if l <= 0.0 || v[0] == v[1] || v[1] == v[2] || v[0] == v[2] {
                continue;
            }
            for k in 0..3 {
                let (a, b) = (v[k], v[(k + 1) % 3]);
                edges.entry((a.min(b), a.max(b))).or_default().push(i);
            }
        }
        let cos_limit = angle_deg.to_radians().cos();
        let mut feature: Vec<(usize, usize)> = edges
            .iter()
            .filter(|(_, ts)| ts.len() == 2 && dot(normals[ts[0]], normals[ts[1]]) < cos_limit)
            .map(|(&e, _)| e)
            .collect();
        // the same surface gives the same lines whatever order the hash map walks in
        feature.sort_unstable();
        FeatureLines::of_edges(&weld.verts, &feature)
    }

    /// The lines where two of `surfaces` meet, by the indices of the two (the lower one first):
    /// the edges they share, such as the rim of an inlet or the edge between two named walls.
    /// Surfaces that touch without sharing an edge (parts that overlap) have no line between them.
    pub fn seams(surfaces: &[&[[V3; 3]]]) -> BTreeMap<(usize, usize), FeatureLines> {
        let all = Aabb::of_points(surfaces.iter().flat_map(|tris| tris.iter()).flatten());
        let diagonal = norm(sub(all.hi, all.lo));
        if !(diagonal.is_finite() && diagonal > 0.0) {
            return BTreeMap::new();
        }
        let mut weld = Weld::new(diagonal);
        let mut edges: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
        for (i, tris) in surfaces.iter().enumerate() {
            for t in tris.iter() {
                let v = [weld.id(t[0]), weld.id(t[1]), weld.id(t[2])];
                for k in 0..3 {
                    let (a, b) = (v[k], v[(k + 1) % 3]);
                    let on = edges.entry((a.min(b), a.max(b))).or_default();
                    if a != b && !on.contains(&i) {
                        on.push(i);
                    }
                }
            }
        }
        let mut between: BTreeMap<(usize, usize), Vec<(usize, usize)>> = BTreeMap::new();
        for (e, on) in edges {
            for (k, &i) in on.iter().enumerate() {
                for &j in &on[k + 1..] {
                    between.entry((i.min(j), i.max(j))).or_default().push(e);
                }
            }
        }
        between
            .into_iter()
            .map(|(pair, mut edges)| {
                edges.sort_unstable();
                (pair, FeatureLines::of_edges(&weld.verts, &edges))
            })
            .collect()
    }

    /// Lines from edges between `verts`: their chains and corners.
    fn of_edges(verts: &[V3], feature: &[(usize, usize)]) -> FeatureLines {
        let mut adjacent: HashMap<usize, Vec<usize>> = HashMap::new();
        for &(a, b) in feature {
            adjacent.entry(a).or_default().push(b);
            adjacent.entry(b).or_default().push(a);
        }
        // chains: edges that share vertices
        let mut parent: Vec<usize> = (0..verts.len()).collect();
        fn root(parent: &mut [usize], mut v: usize) -> usize {
            while parent[v] != v {
                parent[v] = parent[parent[v]];
                v = parent[v];
            }
            v
        }
        for &(a, b) in feature {
            let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
            parent[ra] = rb;
        }
        let mut length: HashMap<usize, f64> = HashMap::new();
        for &(a, b) in feature {
            let r = root(&mut parent, a);
            *length.entry(r).or_insert(0.0) += norm(sub(verts[a], verts[b]));
        }
        let cos_turn = (180.0 - CORNER_TURN).to_radians().cos();
        let mut corners: Vec<(V3, f64)> = Vec::new();
        let mut at: Vec<usize> = adjacent.keys().copied().collect();
        at.sort_unstable();
        for v in at {
            let nb = &adjacent[&v];
            let corner = nb.len() != 2 || {
                let (u, w) = (sub(verts[nb[0]], verts[v]), sub(verts[nb[1]], verts[v]));
                dot(u, w) > cos_turn * norm(u) * norm(w)
            };
            if corner {
                let r = root(&mut parent, v);
                corners.push((verts[v], length[&r]));
            }
        }
        let segs: Vec<[V3; 2]> = feature.iter().map(|&(a, b)| [verts[a], verts[b]]).collect();
        let chain: Vec<f64> = feature.iter().map(|&(a, _)| length[&root(&mut parent, a)]).collect();
        let bvh = Bvh::new(segs.iter().map(|s| Aabb::of_points(s.iter())).collect());
        FeatureLines { segs, chain, bvh, corners }
    }

    pub fn is_empty(&self) -> bool {
        self.segs.is_empty()
    }

    pub fn len(&self) -> usize {
        self.segs.len()
    }

    /// The point nearest to `p` of the lines that belong to a chain at least `min_chain` long, if
    /// one is within `r` of it: a short chain is a detail of the surface, not an edge to follow.
    pub fn nearest(&self, p: V3, r: f64, min_chain: f64) -> Option<V3> {
        let q = Aabb { lo: [p[0] - r, p[1] - r, p[2] - r], hi: [p[0] + r, p[1] + r, p[2] + r] };
        let mut best: Option<(f64, V3)> = None;
        self.bvh.query_box(&q, |i| {
            if self.chain[i] < min_chain {
                return;
            }
            let c = closest_on_segment(p, self.segs[i][0], self.segs[i][1]);
            let d = norm(sub(c, p));
            if d <= r && best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, c));
            }
        });
        best.map(|(_, c)| c)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 12 triangles of the cube [0, 1]^3.
    fn cube() -> Vec<[V3; 3]> {
        let p = |x: f64, y: f64, z: f64| [x, y, z];
        let quads = [
            [p(0., 0., 0.), p(0., 1., 0.), p(1., 1., 0.), p(1., 0., 0.)],
            [p(0., 0., 1.), p(1., 0., 1.), p(1., 1., 1.), p(0., 1., 1.)],
            [p(0., 0., 0.), p(1., 0., 0.), p(1., 0., 1.), p(0., 0., 1.)],
            [p(0., 1., 0.), p(0., 1., 1.), p(1., 1., 1.), p(1., 1., 0.)],
            [p(0., 0., 0.), p(0., 0., 1.), p(0., 1., 1.), p(0., 1., 0.)],
            [p(1., 0., 0.), p(1., 1., 0.), p(1., 1., 1.), p(1., 0., 1.)],
        ];
        quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect()
    }

    #[test]
    fn a_cube_has_twelve_edges_and_eight_corners() {
        let f = FeatureLines::new(&cube(), 40.0);
        // the diagonals of the faces are flat, the 12 edges of the cube are not
        assert_eq!(f.len(), 12);
        assert_eq!(f.corners.len(), 8);
        let c = f.nearest([0.5, 0.01, -0.02], 0.1, 1.0).unwrap();
        assert!((c[0] - 0.5).abs() < 1e-12 && c[1].abs() < 1e-12 && c[2].abs() < 1e-12, "{c:?}");
        assert!(f.nearest([0.5, 0.5, 0.5], 0.1, 0.0).is_none());
        // the 12 edges of a cube make one chain of 12 m; a chain longer than that does not count
        assert!(f.nearest([0.5, 0.01, -0.02], 0.1, 13.0).is_none());
        // a limit above 90° finds nothing on a cube
        assert!(FeatureLines::new(&cube(), 95.0).is_empty());
    }

    #[test]
    fn a_smooth_surface_has_no_lines() {
        // a coarse sphere: neighbouring triangles differ by a few degrees
        let n = 24;
        let pt = |i: usize, j: usize| {
            let (th, ph) = (std::f64::consts::PI * i as f64 / n as f64, 2.0 * std::f64::consts::PI * j as f64 / (2 * n) as f64);
            [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()]
        };
        let mut t = Vec::new();
        for i in 0..n {
            for j in 0..2 * n {
                let (a, b, c, d) = (pt(i, j), pt(i + 1, j), pt(i + 1, j + 1), pt(i, j + 1));
                if i > 0 {
                    t.push([a, b, d]);
                }
                if i + 1 < n {
                    t.push([b, c, d]);
                }
            }
        }
        assert!(FeatureLines::new(&t, 40.0).is_empty());
    }
}
