// SPDX-License-Identifier: AGPL-3.0-or-later
//! Mesh optimisation after the prism layers: moves points of the worst cells to bring the
//! worst non-orthogonality down, keeping the walls where they are.
//!
//! Prism layers over a snapped wall leave a few cells badly distorted: where a stack is thinned
//! next to a full one, at the end of the layers, over a warped wall face. Those faces are 80°
//! or more off orthogonal, and the explicit parts of the discretisation (non-orthogonal
//! corrections, gradients) can grow there from step to step. This pass looks only at the cells
//! around faces above a limit. Each of their points is moved towards the inverse-distance
//! weighted mean of its edge neighbours (so a point in a thin layer stays among the points
//! close to it) by the largest of a few step lengths that makes the worst face around it
//! better, and only if every cell around it keeps a positive volume, every face stays crossed
//! forwards by the line between its cell centres and no skewness grows beyond its old value
//! or [`MAX_SKEW`]. Points on walls never move. Points on one plane (a symmetry plane, a
//! domain side) slide in it; points where two boundaries meet stay put.
//!
//! The worst face can only get better: each accepted move lowers the worst face around the
//! point it moves, and the faces it touches are all around that point.

use crate::geom::{add, dot, norm, polygon, scale, sub};
use crate::{PatchKind, PolyMesh, V3};

/// A move may leave a face's skewness at most this large, or as large as it was.
pub const MAX_SKEW: f64 = 4.0;

/// What [`improve`] did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OptimiseReport {
    /// Internal faces above the limit before and after.
    pub bad_before: usize,
    pub bad_after: usize,
    /// Worst non-orthogonality before and after, degrees.
    pub worst_before: f64,
    pub worst_after: f64,
    /// Accepted point moves, over all sweeps.
    pub moves: usize,
    pub sweeps: usize,
}

#[derive(Clone, Copy, PartialEq)]
enum Freedom {
    Free,
    /// In the plane of this unit normal.
    Plane(V3),
    Fixed,
}

struct Local<'a> {
    m: &'a PolyMesh,
    pts: Vec<V3>,
    fc: Vec<V3>,
    fa: Vec<V3>,
    cc: Vec<V3>,
    cv: Vec<f64>,
    /// point -> faces, point -> cells (CSR)
    pf: (Vec<usize>, Vec<usize>),
    pc: (Vec<usize>, Vec<usize>),
}

fn csr(n: usize, pairs: impl Iterator<Item = (usize, usize)> + Clone) -> (Vec<usize>, Vec<usize>) {
    let mut start = vec![0usize; n + 1];
    for (p, _) in pairs.clone() {
        start[p + 1] += 1;
    }
    for i in 0..n {
        start[i + 1] += start[i];
    }
    let mut fill = start.clone();
    let mut items = vec![0usize; start[n]];
    for (p, x) in pairs {
        items[fill[p]] = x;
        fill[p] += 1;
    }
    (start, items)
}

fn row(c: &(Vec<usize>, Vec<usize>), i: usize) -> &[usize] {
    &c.1[c.0[i]..c.0[i + 1]]
}

impl<'a> Local<'a> {
    fn new(m: &'a PolyMesh) -> Local<'a> {
        let np = m.n_points();
        let pf = csr(np, (0..m.n_faces()).flat_map(|f| m.face(f).iter().map(move |&p| (p, f))));
        let pc = {
            let mut pairs: Vec<(usize, usize)> = Vec::new();
            for c in 0..m.n_cells() {
                for p in m.cell_points(c) {
                    pairs.push((p, c));
                }
            }
            csr(np, pairs.into_iter())
        };
        Local {
            m,
            pts: m.points().to_vec(),
            fc: m.face_centres().to_vec(),
            fa: m.face_areas().to_vec(),
            cc: m.cell_centres().to_vec(),
            cv: m.cell_volumes().to_vec(),
            pf,
            pc,
        }
    }

    fn face_geo(&self, f: usize) -> (V3, V3) {
        let fp: Vec<V3> = self.m.face(f).iter().map(|&p| self.pts[p]).collect();
        polygon(&fp)
    }

    fn cell_geo(&self, c: usize, fc: &dyn Fn(usize) -> (V3, V3)) -> (V3, f64) {
        let own = self.m.owner();
        let faces = self.m.cell_faces(c);
        let seen = |f: usize| {
            let (x, s) = fc(f);
            if own[f] == c {
                (x, s)
            } else {
                (x, scale(s, -1.0))
            }
        };
        let mut est = [0.0; 3];
        for &f in faces {
            est = add(est, seen(f).0);
        }
        est = scale(est, 1.0 / faces.len() as f64);
        let (mut vol3, mut ctr) = (0.0, [0.0; 3]);
        for &f in faces {
            let (x, s) = seen(f);
            let v = dot(s, sub(x, est));
            vol3 += v;
            ctr = add(ctr, scale(add(scale(x, 0.75), scale(est, 0.25)), v));
        }
        if vol3.abs() > 1e-300 {
            (scale(ctr, 1.0 / vol3), vol3 / 3.0)
        } else {
            (est, 0.0)
        }
    }

    /// Non-orthogonality (degrees) and skewness of internal face `f`, from the given centres.
    fn metrics(fc: V3, fa: V3, co: V3, cn: V3) -> (f64, f64) {
        let d = sub(cn, co);
        let ds = dot(d, fa);
        let cos = ds / (norm(d) * norm(fa)).max(1e-300);
        let angle = cos.clamp(-1.0, 1.0).acos().to_degrees();
        let skew = if ds.abs() > 1e-300 {
            let t = dot(sub(fc, co), fa) / ds;
            norm(sub(fc, add(co, scale(d, t)))) / norm(d).max(1e-300)
        } else {
            f64::INFINITY
        };
        (angle, skew)
    }

    /// Non-orthogonality of face `f`: against the line between its cell centres, or for a
    /// boundary face against the line from its cell's centre to the face centre (a prism over a
    /// snapped wall face can lean far off it, and the wall's own gradients then lean with it).
    fn angle(&self, f: usize) -> f64 {
        let o = self.m.owner()[f];
        let other = if f < self.m.n_internal_faces() {
            self.cc[self.m.neighbour()[f]]
        } else {
            self.fc[f]
        };
        Self::metrics(self.fc[f], self.fa[f], self.cc[o], other).0
    }

    /// The faces whose metrics depend on point `p`: all faces of the cells around it.
    fn faces_around(&self, p: usize) -> Vec<usize> {
        let mut v: Vec<usize> = row(&self.pc, p).iter().flat_map(|&c| self.m.cell_faces(c).iter().copied()).collect();
        v.sort_unstable();
        v.dedup();
        v
    }

    /// Worst angle and skewness of each face in `faces`, and whether the geometry is valid,
    /// with point `p` at `x` (the rest as they are).
    fn evaluate(&self, p: usize, x: V3, faces: &[usize]) -> Option<Vec<(f64, f64)>> {
        let own = self.m.owner();
        let nb = self.m.neighbour();
        let ni = self.m.n_internal_faces();
        let moved: Vec<usize> = row(&self.pf, p).to_vec();
        let geo_of = |f: usize| -> (V3, V3) {
            if moved.contains(&f) {
                let fp: Vec<V3> = self.m.face(f).iter().map(|&q| if q == p { x } else { self.pts[q] }).collect();
                polygon(&fp)
            } else {
                (self.fc[f], self.fa[f])
            }
        };
        let cells: &[usize] = row(&self.pc, p);
        let mut cgeo: Vec<(usize, V3, f64)> = Vec::with_capacity(cells.len());
        for &c in cells {
            let (cc, cv) = self.cell_geo(c, &geo_of);
            if cv <= 0.0 {
                return None;
            }
            cgeo.push((c, cc, cv));
        }
        let centre = |c: usize| cgeo.iter().find(|g| g.0 == c).map_or(self.cc[c], |g| g.1);
        let mut out = Vec::with_capacity(faces.len());
        for &f in faces {
            let (fc, fa) = geo_of(f);
            let co = centre(own[f]);
            if f < ni {
                let cn = centre(nb[f]);
                if dot(sub(cn, co), fa) <= 0.0 {
                    return None;
                }
                out.push(Self::metrics(fc, fa, co, cn));
            } else {
                // the owner's centre must stay inside its boundary face
                if dot(sub(fc, co), fa) <= 0.0 {
                    return None;
                }
                out.push(Self::metrics(fc, fa, co, fc));
            }
        }
        Some(out)
    }

    fn apply(&mut self, p: usize, x: V3) {
        self.pts[p] = x;
        for &f in row(&self.pf, p).to_vec().iter() {
            let (c, a) = self.face_geo(f);
            self.fc[f] = c;
            self.fa[f] = a;
        }
        for &c in row(&self.pc, p).to_vec().iter() {
            let (cc, cv) = self.cell_geo(c, &|f| (self.fc[f], self.fa[f]));
            self.cc[c] = cc;
            self.cv[c] = cv;
        }
    }
}

fn freedoms(m: &PolyMesh) -> Vec<Freedom> {
    let mut fr = vec![Freedom::Free; m.n_points()];
    let fa = m.face_areas();
    for p in m.patches() {
        let wall = p.kind == PatchKind::Wall;
        for f in p.faces() {
            let a = norm(fa[f]);
            let u = if a > 0.0 { scale(fa[f], 1.0 / a) } else { [0.0; 3] };
            for &q in m.face(f) {
                fr[q] = match fr[q] {
                    _ if wall || a <= 0.0 => Freedom::Fixed,
                    Freedom::Free => Freedom::Plane(u),
                    Freedom::Plane(v) if dot(u, v).abs() > 0.9999 => Freedom::Plane(v),
                    _ => Freedom::Fixed,
                };
            }
        }
    }
    fr
}

/// Move points around internal faces more than `limit` degrees off orthogonal, `sweeps` times
/// over, to lower the worst non-orthogonality (see the module docs). Returns the improved mesh.
pub fn improve(mesh: &PolyMesh, limit: f64, sweeps: usize) -> (PolyMesh, OptimiseReport) {
    let mut l = Local::new(mesh);
    let fr = freedoms(mesh);
    let ni = mesh.n_internal_faces();
    let nf = mesh.n_faces();
    let bad = |l: &Local| -> Vec<usize> { (0..nf).filter(|&f| l.angle(f) > limit).collect() };
    let worst = |l: &Local| (0..nf).map(|f| l.angle(f)).fold(0.0f64, f64::max);
    let first = bad(&l);
    let mut report = OptimiseReport {
        bad_before: first.len(),
        worst_before: worst(&l),
        ..Default::default()
    };
    // point neighbours along edges
    let edges = {
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        for f in 0..mesh.n_faces() {
            let fp = mesh.face(f);
            for i in 0..fp.len() {
                let (a, b) = (fp[i], fp[(i + 1) % fp.len()]);
                pairs.push((a, b));
                pairs.push((b, a));
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        csr(mesh.n_points(), pairs.into_iter())
    };
    let mut faces_bad = first;
    for _ in 0..sweeps {
        if faces_bad.is_empty() {
            break;
        }
        report.sweeps += 1;
        let mut cand: Vec<usize> = faces_bad
            .iter()
            .flat_map(|&f| {
                if f < ni {
                    vec![mesh.owner()[f], mesh.neighbour()[f]]
                } else {
                    vec![mesh.owner()[f]]
                }
            })
            .flat_map(|c| mesh.cell_points(c))
            .filter(|&p| fr[p] != Freedom::Fixed)
            .collect();
        cand.sort_unstable();
        cand.dedup();
        let mut moved = 0;
        for &p in &cand {
            let faces = l.faces_around(p);
            let Some(now) = l.evaluate(p, l.pts[p], &faces) else { continue };
            let now_worst = now.iter().map(|x| x.0).fold(0.0f64, f64::max);
            if now_worst <= limit {
                continue;
            }
            // inverse-distance weighted mean of the edge neighbours
            let x0 = l.pts[p];
            let (mut sw, mut sx) = (0.0, [0.0; 3]);
            for &q in row(&edges, p) {
                let d = norm(sub(l.pts[q], x0));
                if d > 0.0 {
                    sw += 1.0 / d;
                    sx = add(sx, scale(l.pts[q], 1.0 / d));
                }
            }
            if sw <= 0.0 {
                continue;
            }
            let mut step = sub(scale(sx, 1.0 / sw), x0);
            if let Freedom::Plane(u) = fr[p] {
                step = sub(step, scale(u, dot(step, u)));
            }
            // the worst face around the point after a move to `x`, if the move is allowed
            let score = |l: &Local, x: V3| -> Option<f64> {
                let next = l.evaluate(p, x, &faces)?;
                let skew_ok = next.iter().zip(&now).all(|(a, b)| a.1 <= b.1.max(MAX_SKEW));
                skew_ok.then(|| next.iter().map(|x| x.0).fold(0.0f64, f64::max))
            };
            let mut best: Option<(V3, f64)> = None;
            for k in [1.0, 0.5, 0.25, 0.1] {
                let x = add(x0, scale(step, k));
                if let Some(w) = score(&l, x).filter(|&w| w < now_worst - 0.01) {
                    best = Some((x, w));
                    break;
                }
            }
            // otherwise a pattern search along the axes (in the plane for a sliding point),
            // from a quarter of the shortest edge down
            if best.is_none() {
                let mut h = row(&edges, p).iter().map(|&q| norm(sub(l.pts[q], x0))).fold(f64::INFINITY, f64::min) * 0.25;
                let (mut x, mut w) = (x0, now_worst);
                for _ in 0..4 {
                    let mut improved = false;
                    for dir in [
                        [1.0, 0.0, 0.0],
                        [-1.0, 0.0, 0.0],
                        [0.0, 1.0, 0.0],
                        [0.0, -1.0, 0.0],
                        [0.0, 0.0, 1.0],
                        [0.0, 0.0, -1.0],
                    ] {
                        let mut d = scale(dir, h);
                        if let Freedom::Plane(u) = fr[p] {
                            d = sub(d, scale(u, dot(d, u)));
                            if norm(d) < 1e-3 * h {
                                continue;
                            }
                        }
                        let y = add(x, d);
                        if let Some(v) = score(&l, y).filter(|&v| v < w - 0.01) {
                            (x, w) = (y, v);
                            improved = true;
                        }
                    }
                    if !improved {
                        h *= 0.5;
                    }
                }
                if w < now_worst - 0.01 {
                    best = Some((x, w));
                }
            }
            if let Some((x, _)) = best {
                l.apply(p, x);
                moved += 1;
            }
        }
        report.moves += moved;
        if moved == 0 {
            break;
        }
        faces_bad = bad(&l);
    }
    report.bad_after = bad(&l).len();
    report.worst_after = worst(&l);
    let mut out = mesh.clone();
    out.set_points(l.pts);
    (out, report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::block::BlockMesh;

    #[test]
    fn a_pushed_point_comes_back_and_the_walls_stay() {
        // a regular box with one inner point pushed far off: its faces go non-orthogonal
        let mut b = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]);
        for side in 0..6 {
            b = b.side(side, &format!("s{side}"), PatchKind::Patch);
        }
        let m = b.build().unwrap();
        let mut pts = m.points().to_vec();
        let inner = (0..pts.len()).find(|&p| pts[p].iter().all(|&c| (c - 0.5).abs() < 1e-9)).unwrap();
        pts[inner] = add(pts[inner], [0.2, 0.15, 0.0]);
        let mut bent = m.clone();
        bent.set_points(pts.clone());
        let (fixed, r) = improve(&bent, 20.0, 10);
        assert!(r.worst_before > 20.0 && r.worst_after < r.worst_before, "{r:?}");
        assert!(r.moves > 0);
        // boundary points stay on their planes, wall-less corner points do not move
        for (p, q) in fixed.points().iter().zip(&pts) {
            for k in 0..3 {
                if (q[k] - 0.0).abs() < 1e-12 || (q[k] - 1.0).abs() < 1e-12 {
                    assert!((p[k] - q[k]).abs() < 1e-12);
                }
            }
        }
        assert!(fixed.cell_volumes().iter().all(|&v| v > 0.0));
    }
}
