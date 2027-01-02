//! Sharp edges of a triangulated surface (feature lines), for putting wall points on them.
//!
//! An edge shared by exactly two triangles whose normals differ by more than the feature angle
//! is a feature edge, also where the two are of surfaces with names of their own (the sides of a
//! box). Where a line ends, three or more meet, or one bends sharply there is a corner. Edges with
//! one triangle (a hole) or three or more (parts that overlap or touch in a dirty STL) are not
//! features: they say nothing about where the surface turns.

use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::search::{Aabb, Bvh};
use crate::V3;
use std::collections::{BTreeMap, HashMap, HashSet};

/// The sharp edges of one surface.
pub struct FeatureLines {
    segs: Vec<[V3; 2]>,
    /// The length of the chain of connected edges each segment belongs to, m.
    chain: Vec<f64>,
    /// The line each segment belongs to: the segments that go on into one another without a corner between them.
    line: Vec<usize>,
    /// The corners at the ends of each line; none for one that closes on itself.
    ends: HashMap<usize, Vec<V3>>,
    bvh: Bvh,
    /// Where a line ends, three or more meet, or one bends by more than [`CORNER_TURN`]: the
    /// corner and the length of the chain of edges it belongs to, m.
    pub corners: Vec<(V3, f64)>,
}

/// A line that turns by more than this, degrees, at a vertex has a corner there.
const CORNER_TURN: f64 = 30.0;

/// Two lines go the same way where the cosine of the angle between them is more than this: 45°.
const SAME_WAY: f64 = 0.7;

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
        FeatureLines { segs: Vec::new(), chain: Vec::new(), line: Vec::new(), ends: HashMap::new(), bvh: Bvh::new(Vec::new()), corners: Vec::new() }
    }

    /// The edges of `tris` where the surface turns by more than `angle_deg` degrees.
    pub fn new(tris: &[[V3; 3]], angle_deg: f64) -> FeatureLines {
        FeatureLines::of_surfaces(&[tris], angle_deg).pop().unwrap_or_else(FeatureLines::none)
    }

    /// The sharp edges of each of `surfaces`: those inside it, and those it shares with one other of them, as the
    /// eaves of a building whose walls and roofs have names of their own. An edge between two of them belongs to
    /// both. How long a chain is and where it has its corners goes by the edges of them all: the eaves and the
    /// corners of a low house are one line.
    pub fn of_surfaces(surfaces: &[&[[V3; 3]]], angle_deg: f64) -> Vec<FeatureLines> {
        let all = Aabb::of_points(surfaces.iter().flat_map(|tris| tris.iter()).flatten());
        let diagonal = norm(sub(all.hi, all.lo));
        if !(diagonal.is_finite() && diagonal > 0.0) || angle_deg <= 0.0 {
            return surfaces.iter().map(|_| FeatureLines::none()).collect();
        }
        let mut weld = Weld::new(diagonal);
        // the triangles at each edge: the surface and the way each one looks
        let mut edges: HashMap<(usize, usize), Vec<(usize, V3)>> = HashMap::new();
        for (i, tris) in surfaces.iter().enumerate() {
            for t in tris.iter() {
                let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                let l = norm(n);
                let v = [weld.id(t[0]), weld.id(t[1]), weld.id(t[2])];
                if l <= 0.0 || v[0] == v[1] || v[1] == v[2] || v[0] == v[2] {
                    continue;
                }
                for k in 0..3 {
                    let (a, b) = (v[k], v[(k + 1) % 3]);
                    edges.entry((a.min(b), a.max(b))).or_default().push((i, scale(n, 1.0 / l)));
                }
            }
        }
        let cos_limit = angle_deg.to_radians().cos();
        let turns = |two: [&(usize, V3); 2]| dot(two[0].1, two[1].1) < cos_limit;
        let mut feature: Vec<((usize, usize), Vec<usize>)> = Vec::new();
        for (e, at) in edges {
            let mut of: Vec<usize> = Vec::new();
            if let ([a, b], true) = (at.as_slice(), at.len() == 2 && at[0].0 != at[1].0) {
                if turns([a, b]) {
                    of.extend([a.0, b.0]);
                }
            } else {
                // each surface by itself: another part may touch it here
                let mut i: Vec<usize> = at.iter().map(|t| t.0).collect();
                i.dedup();
                of.extend(i.into_iter().filter(|i| matches!(at.iter().filter(|t| t.0 == *i).collect::<Vec<_>>().as_slice(), [a, b] if turns([a, b]))));
            }
            if !of.is_empty() {
                feature.push((e, of));
            }
        }
        // the same surface gives the same lines whatever order the hash map walks in
        feature.sort_unstable();
        let lines = FeatureLines::of_edges(&weld.verts, &feature.iter().map(|f| f.0).collect::<Vec<_>>());
        if surfaces.len() == 1 {
            return vec![lines];
        }
        let one = |i: usize| {
            let on: Vec<usize> = (0..feature.len()).filter(|&k| feature[k].1.contains(&i)).collect();
            let segs: Vec<[V3; 2]> = on.iter().map(|&k| lines.segs[k]).collect();
            let ends: HashSet<[u64; 3]> = segs.iter().flatten().map(|v| v.map(f64::to_bits)).collect();
            FeatureLines {
                chain: on.iter().map(|&k| lines.chain[k]).collect(),
                line: on.iter().map(|&k| lines.line[k]).collect(),
                ends: on.iter().filter_map(|&k| lines.ends.get_key_value(&lines.line[k])).map(|(line, ends)| (*line, ends.clone())).collect(),
                bvh: Bvh::new(segs.iter().map(|s| Aabb::of_points(s.iter())).collect()),
                corners: lines.corners.iter().filter(|(c, _)| ends.contains(&c.map(f64::to_bits))).copied().collect(),
                segs,
            }
        };
        (0..surfaces.len()).map(one).collect()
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
        // the edges at each vertex, with their other ends
        let mut adjacent: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
        for (k, &(a, b)) in feature.iter().enumerate() {
            adjacent.entry(a).or_default().push((b, k));
            adjacent.entry(b).or_default().push((a, k));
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
        let mut end_at: Vec<usize> = Vec::new();
        let mut line: Vec<usize> = (0..feature.len()).collect();
        let mut at: Vec<usize> = adjacent.keys().copied().collect();
        at.sort_unstable();
        for v in at {
            let nb = &adjacent[&v];
            let corner = nb.len() != 2 || {
                let (u, w) = (sub(verts[nb[0].0], verts[v]), sub(verts[nb[1].0], verts[v]));
                dot(u, w) > cos_turn * norm(u) * norm(w)
            };
            if corner {
                let r = root(&mut parent, v);
                corners.push((verts[v], length[&r]));
                end_at.push(v);
            } else {
                let (one, other) = (root(&mut line, nb[0].1), root(&mut line, nb[1].1));
                line[one] = other;
            }
        }
        let line: Vec<usize> = (0..feature.len()).map(|k| root(&mut line, k)).collect();
        let mut ends: HashMap<usize, Vec<V3>> = HashMap::new();
        for v in end_at {
            for &(_, k) in &adjacent[&v] {
                ends.entry(line[k]).or_default().push(verts[v]);
            }
        }
        let segs: Vec<[V3; 2]> = feature.iter().map(|&(a, b)| [verts[a], verts[b]]).collect();
        let chain: Vec<f64> = feature.iter().map(|&(a, _)| length[&root(&mut parent, a)]).collect();
        let bvh = Bvh::new(segs.iter().map(|s| Aabb::of_points(s.iter())).collect());
        FeatureLines { segs, chain, line, ends, bvh, corners }
    }

    pub fn is_empty(&self) -> bool {
        self.segs.is_empty()
    }

    pub fn len(&self) -> usize {
        self.segs.len()
    }

    /// Where the lines cross the plane through `at` with the unit normal `n` or end on it, each with
    /// the length of the chain it belongs to. Within `tol` of the plane is on it, and a line that
    /// lies in it crosses it nowhere.
    pub fn across(&self, at: V3, n: V3, tol: f64) -> Vec<(V3, f64)> {
        let height = |v: V3| Some(dot(sub(v, at), n)).filter(|h| h.abs() > tol).unwrap_or(0.0);
        let mut out = Vec::new();
        for (&[a, b], &chain) in self.segs.iter().zip(&self.chain) {
            let (ha, hb) = (height(a), height(b));
            if ha * hb <= 0.0 && ha != hb {
                out.push((add(a, scale(sub(b, a), ha / (ha - hb))), chain));
            }
        }
        out
    }

    /// The point nearest to `p` of the lines that belong to a chain at least `min_chain` long, if
    /// one is within `r` of it: a short chain is a detail of the surface, not an edge to follow.
    pub fn nearest(&self, p: V3, r: f64, min_chain: f64) -> Option<V3> {
        self.nearest_where(p, r, min_chain, |_| true)
    }

    /// The same among the places that are `wanted`.
    pub fn nearest_where(&self, p: V3, r: f64, min_chain: f64, wanted: impl Fn(V3) -> bool) -> Option<V3> {
        let q = Aabb { lo: [p[0] - r, p[1] - r, p[2] - r], hi: [p[0] + r, p[1] + r, p[2] + r] };
        let mut best: Option<(f64, V3)> = None;
        self.bvh.query_box(&q, |i| {
            if self.chain[i] < min_chain {
                return;
            }
            let c = closest_on_segment(p, self.segs[i][0], self.segs[i][1]);
            let d = norm(sub(c, p));
            if d <= r && best.is_none_or(|(bd, _)| d < bd) && wanted(c) {
                best = Some((d, c));
            }
        });
        best.map(|(_, c)| c)
    }

    /// Do two lines run side by side, less than `r` apart, one through `a` and one of `others` through `b`? The two edges round
    /// a sheet do. A line that has both points does not, nor do two that meet at a corner, however narrow it is: the space
    /// between them runs out there. Nor do two with a third between them that meets the first like that: a surface that folds to
    /// and fro, as a nose that was closed the wrong way round, has such lines by the dozen, and no rim.
    pub fn beside(&self, a: V3, others: &FeatureLines, b: V3, r: f64) -> bool {
        let tol = 1e-6 * r;
        let at_a = self.within(a, tol);
        others.within(b, tol).into_iter().any(|(j, _)| {
            let ends = others.ends.get(&others.line[j]);
            let meet = |i: usize| self.ends.get(&self.line[i]).zip(ends).is_some_and(|(one, other)| one.iter().any(|c| other.contains(c)));
            let along = |i: usize| dot(self.way(i), others.way(j)).abs() > SAME_WAY;
            let off = || others.within(a, r).into_iter().filter(|(k, _)| others.line[*k] == others.line[j]).map(|(_, d)| d).fold(f64::INFINITY, f64::min);
            at_a.iter().filter(|&&(i, _)| along(i) && !meet(i)).any(|&(i, _)| {
                let off = off();
                (tol..r).contains(&off) && !self.folds(i, a, off)
            })
        })
    }

    /// Does another line come nearer to `p` than `off`, from a corner that it shares with the line of segment `i`, less than 45°
    /// from that one?
    fn folds(&self, i: usize, p: V3, off: f64) -> bool {
        let ends = |k: usize| self.ends.get(&self.line[k]).map(Vec::as_slice).unwrap_or(&[]);
        let away = |k: usize, c: &V3| scale(self.way(k), if norm(sub(self.segs[k][0], *c)) < norm(sub(self.segs[k][1], *c)) { 1.0 } else { -1.0 });
        let narrow = |k: usize| ends(i).iter().filter(|c| ends(k).contains(c)).any(|c| dot(away(i, c), away(k, c)) > SAME_WAY);
        self.within(p, off).into_iter().any(|(k, _)| self.line[k] != self.line[i] && narrow(k))
    }

    /// The way that segment `i` goes, 1 long.
    fn way(&self, i: usize) -> V3 {
        let along = sub(self.segs[i][1], self.segs[i][0]);
        scale(along, 1.0 / norm(along))
    }

    /// The segments within `r` of `p`, each with how far off it is.
    fn within(&self, p: V3, r: f64) -> Vec<(usize, f64)> {
        let mut out = Vec::new();
        self.bvh.query_box(&Aabb { lo: p.map(|v| v - r), hi: p.map(|v| v + r) }, |i| {
            let d = norm(sub(closest_on_segment(p, self.segs[i][0], self.segs[i][1]), p));
            if d <= r {
                out.push((i, d));
            }
        });
        out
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

    /// A cube whose sides have names of their own has the edges of a cube: each side the four round it, the walls and
    /// the lid of a house those they share.
    #[test]
    fn named_sides_share_the_edges_between_them() {
        let cube = cube();
        let sides: Vec<&[[V3; 3]]> = cube.chunks(2).collect();
        for f in FeatureLines::of_surfaces(&sides, 40.0) {
            assert_eq!((f.len(), f.corners.len()), (4, 4));
            // one chain of twelve edges, not of the four round this side
            assert!(f.chain.iter().chain(f.corners.iter().map(|c| &c.1)).all(|l| (l - 12.0).abs() < 1e-12), "{:?}", f.chain);
        }
        let house: [&[[V3; 3]]; 3] = [&cube[4..], &cube[2..4], &cube[..2]];
        let count = |angle: f64| FeatureLines::of_surfaces(&house, angle).iter().map(|f| (f.len(), f.corners.len())).collect::<Vec<_>>();
        assert_eq!(count(40.0), [(12, 8), (4, 4), (4, 4)]);
        assert_eq!(count(95.0), [(0, 0); 3]);
        // by itself the lid has only free edges
        assert!(FeatureLines::new(house[1], 40.0).is_empty());

        // another cube on top of it, with its own sides: every one keeps its edges, also where they lie on one another
        let above: Vec<[V3; 3]> = cube.iter().map(|t| t.map(|v| [v[0], v[1], v[2] + 1.0])).collect();
        let both = FeatureLines::of_surfaces(&[&cube, &above], 40.0);
        assert!(both.iter().all(|f| (f.len(), f.corners.len()) == (12, 8)));
    }

    /// The two edges round a sheet run side by side, also round a disc and where its sides have names. One edge does not run
    /// beside itself, nor beside the one it meets at a corner, however narrow that is.
    #[test]
    fn the_two_edges_round_a_sheet_run_side_by_side() {
        let sheet: Vec<[V3; 3]> = cube().iter().map(|t| t.map(|v| [0.1 * v[0], v[1], v[2]])).collect();
        let f = FeatureLines::new(&sheet, 40.0);
        let (a, b) = ([0.0, 0.5, 1.0], [0.1, 0.8, 1.0]);
        assert!(f.beside(a, &f, b, 0.15) && f.beside(b, &f, a, 0.15));
        assert!(!f.beside(a, &f, b, 0.09), "they are 0.1 apart");
        assert!(!f.beside(a, &f, [0.0, 0.8, 1.0], 0.5), "one edge");
        assert!(!f.beside([0.0, 0.95, 1.0], &f, [0.0, 1.0, 0.95], 0.5), "round a corner");
        assert!(f.beside([0.0, 1.0, 1.0], &f, [0.1, 1.0, 1.0], 0.15), "from corner to corner");
        assert!(!f.beside([0.0, 0.5, 0.9], &f, b, 0.5), "that point is on no edge");
        let named: Vec<&[[V3; 3]]> = sheet.chunks(2).collect();
        let named = FeatureLines::of_surfaces(&named, 40.0);
        let front = named.iter().position(|f| f.nearest(a, 1e-9, 0.0).is_some()).unwrap();
        let back = named.iter().position(|f| f.nearest(b, 1e-9, 0.0).is_some()).unwrap();
        assert!(named[front].beside(a, &named[back], b, 0.15));

        // a disc 1 m across and 0.05 m thick, and a wedge whose sides meet at 11°
        let ring = |n: usize, z: f64| (0..n).map(move |i| (std::f64::consts::TAU * i as f64 / n as f64).sin_cos()).map(move |(s, c)| [0.5 * c, 0.5 * s, z]).collect::<Vec<V3>>();
        let solid = |low: &[V3], high: &[V3]| {
            let n = low.len();
            let round = (0..n).flat_map(|i| [[low[i], low[(i + 1) % n], high[(i + 1) % n]], [low[i], high[(i + 1) % n], high[i]]]);
            round.chain((1..n - 1).flat_map(|i| [[high[0], high[i], high[i + 1]], [low[0], low[i + 1], low[i]]])).collect::<Vec<_>>()
        };
        let disc = FeatureLines::new(&solid(&ring(48, 0.0), &ring(48, 0.05)), 40.0);
        assert!(disc.corners.is_empty());
        assert!(disc.beside([0.5, 0.0, 0.0], &disc, ring(48, 0.05)[1], 0.1));
        assert!(!disc.beside([0.5, 0.0, 0.0], &disc, ring(48, 0.0)[1], 0.1));
        let tail = [[0.0, -0.1], [1.0, 0.0], [0.0, 0.1]];
        let wedge = FeatureLines::new(&solid(&tail.map(|[x, y]| [x, y, 0.0]), &tail.map(|[x, y]| [x, y, 1.0])), 40.0);
        let (over, under) = ([0.9, 0.01, 0.0], [0.9, -0.01, 0.0]);
        assert!(wedge.nearest(over, 1e-9, 0.0).is_some() && wedge.nearest(under, 1e-9, 0.0).is_some());
        assert!(!wedge.beside(over, &wedge, under, 0.1));
    }

    /// A nose closed the wrong way round: each point of the ring goes to the other side of the line at its tip, so every second
    /// triangle looks backwards. Its sharp edges run side by side too, 1758 times here, and none of them is that of a sheet.
    #[test]
    fn a_surface_that_folds_to_and_fro_has_no_rim() {
        let n = 48;
        let round = |i: usize| (std::f64::consts::TAU * i as f64 / n as f64).sin_cos();
        let (ring, tip) = (|i: usize| [0.03, 0.4 * round(i).1, 0.2 * round(i).0], |i: usize| [0.0, 0.0, -0.05 * round(i).0]);
        let nose: Vec<[V3; 3]> = (0..n).flat_map(|i| [[tip(i), ring(i), ring(i + 1)], [tip(i), ring(i + 1), tip(i + 1)]]).collect();
        let f = FeatureLines::new(&nose, 40.0);
        assert!(f.len() > n, "{} sharp edges", f.len());
        let on: Vec<V3> = f.segs.iter().map(|s| add(s[0], scale(sub(s[1], s[0]), 0.4))).collect();
        let beside: usize = on.iter().map(|a| on.iter().filter(|b| f.beside(*a, &f, **b, 0.05)).count()).sum();
        // (a few cross one another, with nothing between them there)
        assert!(beside < 20, "{beside}");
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
