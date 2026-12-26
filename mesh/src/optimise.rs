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
//!
//! The centre and volume of each cell a trial move touches come from the rule the mesh itself
//! uses ([`cell_centre_volume`]: pyramids, and for a thin cell with warped faces the mid-surface
//! centre and the exact volume), not from a formula of this module's own. Prism layers are thin
//! cells over warped faces: with a formula of its own the pass improved a mesh nobody sees and
//! left the mesh the solver sees worse than it found it.

use crate::geom::{add, cell_centre_volume, dot, norm, polygon, scale, sub, CellSource};
use crate::{PatchKind, PolyMesh, V3};

pub mod transition;

/// A move may leave a face's skewness at most this large, or as large as it was.
pub const MAX_SKEW: f64 = 4.0;

/// How [`improve_with`] takes the centre of a tetrahedron.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TetCentre {
    /// By the mesh's own rule ([`cell_centre_volume`]), as the solver sees the cell: a tetrahedron, flat
    /// or not, has its centre in its centroid.
    #[default]
    Mesh,
    /// At its centroid. The cells of a polyhedral mesh are the dual of the tetrahedra, with a point
    /// of the dual at each centroid: nobody sees the tetrahedra as cells, and the lines that are to
    /// be orthogonal to the faces are the ones between centroids. This holds whatever the mesh's rule
    /// is: when that one had flat tetrahedra in the middle of their faces, the pass made them look
    /// orthogonal at centres the dual does not use, and the polyhedral mesh of the Rudolph part had
    /// 53 cells above 70° where the centroids give 2.
    Centroid,
}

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
    /// The least volume each cell may be left with.
    least: Vec<f64>,
    tets: TetCentre,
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
    #[cfg(test)]
    fn new(m: &'a PolyMesh) -> Local<'a> {
        Local::with(m, TetCentre::Mesh)
    }

    fn with(m: &'a PolyMesh, tets: TetCentre) -> Local<'a> {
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
        let mut l = Local {
            m,
            pts: m.points().to_vec(),
            fc: m.face_centres().to_vec(),
            fa: m.face_areas().to_vec(),
            cc: m.cell_centres().to_vec(),
            cv: m.cell_volumes().to_vec(),
            least: vec![0.0; m.n_cells()],
            tets,
            pf,
            pc,
        };
        if tets == TetCentre::Centroid {
            for c in (0..m.n_cells()).filter(|&c| m.cell_faces(c).len() == 4) {
                let (cc, cv) = l.cell_geo(c, &|f| (l.fc[f], l.fa[f]), &|q| l.pts[q]);
                l.cc[c] = cc;
                l.cv[c] = cv;
            }
        }
        l
    }

    fn face_geo(&self, f: usize) -> (V3, V3) {
        let fp: Vec<V3> = self.m.face(f).iter().map(|&p| self.pts[p]).collect();
        polygon(&fp)
    }

    /// Centre and volume of cell `c` with its faces as `geo` gives them and its points as `pt`
    /// gives them: the mesh's own rule.
    fn cell_geo(&self, c: usize, geo: &dyn Fn(usize) -> (V3, V3), pt: &dyn Fn(usize) -> V3) -> (V3, f64) {
        let faces = self.m.cell_faces(c);
        if self.tets == TetCentre::Centroid && faces.len() == 4 {
            return self.centroid_volume(c, faces, geo);
        }
        let cell = Trial { m: self.m, geo, pt };
        cell_centre_volume(&cell, c, faces)
    }

    /// Centroid and volume of the tetrahedron `c` with faces `faces` as `geo` gives them: the
    /// pyramids on its faces, from the mean of its faces' centres (exact for flat faces).
    fn centroid_volume(&self, c: usize, faces: &[usize], geo: &dyn Fn(usize) -> (V3, V3)) -> (V3, f64) {
        let own = self.m.owner();
        let seen = |f: usize| {
            let (x, s) = geo(f);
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
        self.quality(f).0
    }

    /// Non-orthogonality and skewness of face `f`.
    fn quality(&self, f: usize) -> (f64, f64) {
        let o = self.m.owner()[f];
        let other = if f < self.m.n_internal_faces() {
            self.cc[self.m.neighbour()[f]]
        } else {
            self.fc[f]
        };
        Self::metrics(self.fc[f], self.fa[f], self.cc[o], other)
    }

    /// The faces whose metrics depend on point `p`: all faces of the cells around it.
    fn faces_around(&self, p: usize) -> Vec<usize> {
        let mut v: Vec<usize> = row(&self.pc, p).iter().flat_map(|&c| self.m.cell_faces(c).iter().copied()).collect();
        v.sort_unstable();
        v.dedup();
        v
    }

    /// Worst angle and skewness of each face in `faces`, and whether the geometry is valid,
    /// with point `p` at `x` (the rest as they are). `folded`: centres on the wrong side of a face
    /// count as an angle over 90 degrees.
    fn evaluate(&self, p: usize, x: V3, faces: &[usize], folded: bool) -> Option<Vec<(f64, f64)>> {
        self.evaluate_with(&|q| if q == p { x } else { self.pts[q] }, row(&self.pf, p), row(&self.pc, p), faces, folded)
    }

    /// The same with the points where `pt_of` has them; `round` and `cells` are the faces and the
    /// cells that have a moved point.
    fn evaluate_with(&self, pt_of: &dyn Fn(usize) -> V3, round: &[usize], cells: &[usize], faces: &[usize], folded: bool) -> Option<Vec<(f64, f64)>> {
        let own = self.m.owner();
        let nb = self.m.neighbour();
        let ni = self.m.n_internal_faces();
        // the faces round the moved points as they are then, made once
        let moved: Vec<(usize, V3, V3)> = round
            .iter()
            .map(|&f| {
                let fp: Vec<V3> = self.m.face(f).iter().map(|&q| pt_of(q)).collect();
                let (c, a) = polygon(&fp);
                (f, c, a)
            })
            .collect();
        let geo_of = |f: usize| -> (V3, V3) {
            match moved.iter().find(|g| g.0 == f) {
                Some(&(_, c, a)) => (c, a),
                None => (self.fc[f], self.fa[f]),
            }
        };
        let mut cgeo: Vec<(usize, V3, f64)> = Vec::with_capacity(cells.len());
        for &c in cells {
            let (cc, cv) = self.cell_geo(c, &geo_of, pt_of);
            if cv <= self.least[c] {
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
                if !folded && dot(sub(cn, co), fa) <= 0.0 {
                    return None;
                }
                out.push(Self::metrics(fc, fa, co, cn));
            } else {
                // the owner's centre must stay inside its boundary face
                if !folded && dot(sub(fc, co), fa) <= 0.0 {
                    return None;
                }
                out.push(Self::metrics(fc, fa, co, fc));
            }
        }
        Some(out)
    }

    fn apply(&mut self, p: usize, x: V3) {
        self.pts[p] = x;
        let (faces, cells) = (row(&self.pf, p).to_vec(), row(&self.pc, p).to_vec());
        self.renew(&faces, &cells);
    }

    /// The faces and then the cells whose points have moved.
    fn renew(&mut self, faces: &[usize], cells: &[usize]) {
        for &f in faces {
            let (c, a) = self.face_geo(f);
            self.fc[f] = c;
            self.fa[f] = a;
        }
        for &c in cells {
            let (cc, cv) = self.cell_geo(c, &|f| (self.fc[f], self.fa[f]), &|q| self.pts[q]);
            self.cc[c] = cc;
            self.cv[c] = cv;
        }
    }
}

/// The faces and points of a mesh while the optimiser tries a move: the faces from `geo`, the
/// points from `pt`. Coupled faces (periodic, interface) are seen from each side, as the mesh
/// itself sees them.
struct Trial<'a> {
    m: &'a PolyMesh,
    geo: &'a dyn Fn(usize) -> (V3, V3),
    pt: &'a dyn Fn(usize) -> V3,
}

impl CellSource for Trial<'_> {
    fn seen(&self, f: usize, c: usize) -> (V3, V3) {
        if self.m.owner()[f] == c {
            (self.geo)(f)
        } else if let Some(cf) = self.m.coupled_face(f) {
            (cf.centre, scale(cf.area, -1.0))
        } else {
            let (x, s) = (self.geo)(f);
            (x, scale(s, -1.0))
        }
    }
    fn face(&self, f: usize) -> (V3, V3) {
        (self.geo)(f)
    }
    fn own_points(&self, f: usize, c: usize) -> bool {
        self.m.owner()[f] == c || self.m.coupled_face(f).is_none()
    }
    fn owns(&self, f: usize, c: usize) -> bool {
        self.m.owner()[f] == c
    }
    fn face_points(&self, f: usize) -> &[usize] {
        self.m.face(f)
    }
    fn point(&self, q: usize) -> V3 {
        (self.pt)(q)
    }
}

/// The most a face may come off orthogonal for another one to be less skewed, degrees.
const SLANTED: f64 = 69.0;

/// How poor a face is, as an angle in degrees: its own, or what its skewness counts as. A skewness of 0.4
/// counts as 60 degrees and one of 0.5, the most the mesh check lets pass, as 70, and none as much as 80.
fn poorness((angle, skew): (f64, f64)) -> f64 {
    let over = skew.min(1e6) - 0.4;
    if over > 0.0 { angle.max(60.0 + 20.0 * over / (over + 0.1)) } else { angle }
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
    improve_with(mesh, limit, sweeps, TetCentre::Mesh)
}

/// [`improve`] of a mesh in the box from `lo` to `hi` that leaves the points `held` where they are,
/// besides those on walls, and lets none out of the box: a cell with a corner pushed out through its
/// flat face on a side of the domain can have better angles, and its volume does not tell. Only
/// faces more than `from` degrees off have the points round them moved; what those moves lower is all
/// that the faces have over `limit`. With `skewed` a skewed face counts as one that far off, see [`poorness`].
pub fn improve_in_box(mesh: &PolyMesh, limit: f64, from: f64, skewed: bool, sweeps: usize, held: &[usize], (lo, hi): (V3, V3)) -> (PolyMesh, OptimiseReport) {
    improve_all(mesh, (limit, from, skewed), sweeps, TetCentre::Mesh, held, Some((lo, hi)))
}

/// Move the cells beside faces more than `from` degrees off orthogonal as wholes, to lower what the
/// faces round them have over `limit` degrees: the points of a cell that are neither `held` nor on
/// the boundary all go the same way. Where the middle of a cell has to come to another place no
/// single point of it can bring it there without folding a face first. Returns how many moves it made.
pub fn shift_in_box(mesh: &PolyMesh, limit: f64, from: f64, rounds: usize, held: &[usize], (lo, hi): (V3, V3)) -> (PolyMesh, usize) {
    /// The longest move, for the size of the cell, and how often it is halved.
    const FIRST: f64 = 0.3;
    const HALVED: usize = 4;
    let mut l = Local::with(mesh, TetCentre::Mesh);
    let mut free: Vec<bool> = freedoms(mesh).iter().map(|f| *f == Freedom::Free).collect();
    held.iter().for_each(|&p| free[p] = false);
    let (own, nb) = (mesh.owner(), mesh.neighbour());
    let once = |mut v: Vec<usize>| { v.sort_unstable(); v.dedup(); v };
    let total = |a: &[(f64, f64)]| a.iter().map(|x| (x.0 - limit).max(0.0).powi(2)).sum::<f64>();
    let mut moves = 0;
    for _ in 0..rounds {
        let mut bad: Vec<(f64, usize)> = (0..nb.len()).map(|f| (l.angle(f), f)).filter(|b| b.0 > from).collect();
        bad.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let before = moves;
        for (_, f) in bad {
            for c in [own[f], nb[f]] {
                let all: Vec<usize> = mesh.cell_points(c).into_iter().filter(|&p| free[p]).collect();
                let away: Vec<usize> = all.iter().copied().filter(|p| !mesh.face(f).contains(p)).collect();
                let mut best: Option<(f64, &Vec<usize>, V3)> = None;
                for set in [&all, &away] {
                    if set.len() < 2 || l.angle(f) <= from {
                        continue;
                    }
                    let round = once(set.iter().flat_map(|&p| row(&l.pf, p).iter().copied()).collect());
                    let cells = once(set.iter().flat_map(|&p| row(&l.pc, p).iter().copied()).collect());
                    let faces = once(cells.iter().flat_map(|&c| mesh.cell_faces(c).iter().copied()).collect());
                    let try_it = |by: V3| {
                        let out = |p: V3| (0..3).any(|a| p[a] + by[a] - lo[a] < 0.2 * (p[a] - lo[a]) || hi[a] - p[a] - by[a] < 0.2 * (hi[a] - p[a]));
                        if set.iter().any(|&p| out(l.pts[p])) {
                            return None;
                        }
                        l.evaluate_with(&|q| if set.binary_search(&q).is_ok() { add(l.pts[q], by) } else { l.pts[q] }, &round, &cells, &faces, true)
                    };
                    let Some(now) = try_it([0.0; 3]) else { continue };
                    let worst = now.iter().map(|x| x.0).fold(0.0f64, f64::max);
                    let start = total(&now);
                    let score = |by: V3| {
                        let next = try_it(by)?;
                        next.iter().zip(&now).all(|(a, b)| a.1 <= b.1.max(MAX_SKEW) && a.0 <= worst.min(b.0.max(80.0))).then(|| total(&next))
                    };
                    let (n, away) = (scale(l.fa[f], 1.0 / norm(l.fa[f]).max(1e-300)), sub(l.cc[c], l.fc[f]));
                    let side = sub(away, scale(n, dot(away, n)));
                    let side = scale(side, 1.0 / norm(side).max(1e-300));
                    let ways = [n, side, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                    let (mut by, mut least) = ([0.0; 3], start);
                    let mut h = FIRST * l.cv[c].abs().cbrt();
                    for _ in 0..=HALVED {
                        let mut better = false;
                        for d in ways.into_iter().flat_map(|w| [scale(w, h), scale(w, -h)]) {
                            if let Some(v) = score(add(by, d)).filter(|&v| v < least - 1e-3 * start) {
                                (by, least, better) = (add(by, d), v, true);
                            }
                        }
                        if !better {
                            h *= 0.5;
                        }
                    }
                    let gain = start - least;
                    if gain > 0.01 * start && best.as_ref().is_none_or(|b| gain > b.0) {
                        best = Some((gain, set, by));
                    }
                }
                if let Some((_, set, by)) = best {
                    set.iter().for_each(|&p| l.pts[p] = add(l.pts[p], by));
                    let round = once(set.iter().flat_map(|&p| row(&l.pf, p).iter().copied()).collect());
                    let cells = once(set.iter().flat_map(|&p| row(&l.pc, p).iter().copied()).collect());
                    l.renew(&round, &cells);
                    moves += 1;
                }
            }
        }
        if moves == before {
            break;
        }
    }
    let mut out = mesh.clone();
    out.set_points(l.pts);
    (out, moves)
}

/// Make cells lower: each of `cells` is a cell, one of its faces and the share of its height over that face
/// it is to keep. Its points that are neither on the face, `held` nor on the boundary come that much nearer to
/// the face, unless that folds or slants a face or skews one past what the mesh check lets pass.
pub fn lower_in_box(mesh: &PolyMesh, cells: &[(usize, usize, f64)], held: &[usize], (lo, hi): (V3, V3)) -> PolyMesh {
    /// The most skewness a face may get.
    const SKEWED: f64 = 0.49;
    let mut l = Local::with(mesh, TetCentre::Mesh);
    let mut free: Vec<bool> = freedoms(mesh).iter().map(|f| *f == Freedom::Free).collect();
    held.iter().for_each(|&p| free[p] = false);
    let once = |mut v: Vec<usize>| { v.sort_unstable(); v.dedup(); v };
    for &(c, f, share) in cells {
        let set: Vec<usize> = once(mesh.cell_points(c).into_iter().filter(|&p| free[p] && !mesh.face(f).contains(&p)).collect());
        let round = once(set.iter().flat_map(|&p| row(&l.pf, p).iter().copied()).collect());
        let beside = once(set.iter().flat_map(|&p| row(&l.pc, p).iter().copied()).collect());
        let faces = once(beside.iter().flat_map(|&c| mesh.cell_faces(c).iter().copied()).collect());
        let n = scale(l.fa[f], 1.0 / norm(l.fa[f]).max(1e-300));
        // some points stay, so the others may have to come nearer than the share says
        let best = [1.0, 1.25, 1.5, 2.0].into_iter().find_map(|more| {
            let k = more * (1.0 - share);
            let moved: Vec<V3> = set.iter().map(|&p| sub(l.pts[p], scale(n, k.min(0.6) * dot(n, sub(l.pts[p], l.fc[f]))))).collect();
            let inside = moved.iter().all(|x| (0..3).all(|a| x[a] > lo[a] && x[a] < hi[a]));
            let to = |q: usize| set.binary_search(&q).map_or(l.pts[q], |i| moved[i]);
            let now = l.evaluate_with(&|q| l.pts[q], &round, &beside, &faces, true)?;
            let next = l.evaluate_with(&to, &round, &beside, &faces, true).filter(|_| inside)?;
            let good = next.iter().zip(&now).all(|(a, b)| a.0 <= b.0.max(SLANTED) && a.1 <= b.1.max(SKEWED));
            // the middle of the cell is what its height goes by
            let high = |x: V3| dot(n, sub(x, l.fc[f])).abs();
            let fresh: Vec<(usize, V3, V3)> = round.iter().map(|&g| { let (x, a) = polygon(&mesh.face(g).iter().map(|&q| to(q)).collect::<Vec<V3>>()); (g, x, a) }).collect();
            let geo = |g: usize| fresh.iter().find(|r| r.0 == g).map_or((l.fc[g], l.fa[g]), |r| (r.1, r.2));
            (good && high(l.cell_geo(c, &geo, &to).0) <= share * high(l.cc[c])).then_some(moved)
        });
        if let Some(moved) = best {
            set.iter().zip(moved).for_each(|(&p, x)| l.pts[p] = x);
            l.renew(&round, &beside);
        }
    }
    let mut out = mesh.clone();
    out.set_points(l.pts);
    out
}

/// [`improve`] with the centre of a tetrahedron taken as `tets` says.
pub fn improve_with(mesh: &PolyMesh, limit: f64, sweeps: usize, tets: TetCentre) -> (PolyMesh, OptimiseReport) {
    improve_all(mesh, (limit, limit, false), sweeps, tets, &[], None)
}

fn improve_all(mesh: &PolyMesh, (limit, from, skewed): (f64, f64, bool), sweeps: usize, tets: TetCentre, held: &[usize], domain: Option<(V3, V3)>) -> (PolyMesh, OptimiseReport) {
    let mut l = Local::with(mesh, tets);
    if skewed {
        // a face is not mended by pressing the cells beside it flat, nor by slanting others
        l.least = l.cv.iter().map(|v| 0.5 * v).collect();
    }
    let mut fr = freedoms(mesh);
    held.iter().for_each(|&p| fr[p] = Freedom::Fixed);
    let ni = mesh.n_internal_faces();
    let nf = mesh.n_faces();
    let poor = |q: (f64, f64)| if skewed { poorness(q) } else { q.0 };
    let bad = |l: &Local| -> Vec<usize> { (0..nf).filter(|&f| poor(l.quality(f)) > from).collect() };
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
    // a point that found no better place is tried again once something in its cells has moved
    let mut clock = 0usize;
    let mut stirred = vec![0usize; mesh.n_cells()];
    let mut settled = vec![usize::MAX; mesh.n_points()];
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
            if settled[p] != usize::MAX && row(&l.pc, p).iter().all(|&c| stirred[c] <= settled[p]) {
                continue;
            }
            settled[p] = clock;
            let faces = l.faces_around(p);
            let Some(now) = l.evaluate(p, l.pts[p], &faces, domain.is_some()) else { continue };
            let now_worst = now.iter().map(|&x| poor(x)).fold(0.0f64, f64::max);
            if now_worst <= from {
                continue;
            }
            // What a move has to lower: the worst angle, or in a box what all of them have over the
            // limit. Round faces whose own points are held no move helps, and with the worst alone
            // to go by their neighbours are bent a little each time without end.
            let total = |a: &[(f64, f64)]| a.iter().map(|&x| (poor(x) - limit).max(0.0).powi(2)).sum::<f64>();
            let measure = |a: &[(f64, f64)]| if domain.is_some() { total(a) } else { a.iter().map(|x| x.0).fold(0.0f64, f64::max) };
            let start = measure(&now);
            let less = if domain.is_some() { 1e-3 * start } else { 0.01 };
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
            // the measure of the faces around the point after a move to `x`, if the move is allowed
            let score = |l: &Local, x: V3| -> Option<f64> {
                // no nearer to a side of the box than a fifth of what it was
                let near = |(lo, hi): (V3, V3)| (0..3).any(|a| x0[a] != lo[a] && x0[a] != hi[a] && (x[a] - lo[a] < 0.2 * (x0[a] - lo[a]) || hi[a] - x[a] < 0.2 * (hi[a] - x0[a])));
                if domain.is_some_and(near) {
                    return None;
                }
                let next = l.evaluate(p, x, &faces, domain.is_some())?;
                let skew_ok = next.iter().zip(&now).all(|(a, b)| a.1 <= b.1.max(MAX_SKEW));
                let worse = domain.is_some() && next.iter().zip(&now).any(|(&a, &b)| poor(a) > now_worst.min(poor(b).max(80.0)) || skewed && a.0 > b.0.max(SLANTED));
                (skew_ok && !worse).then(|| measure(&next))
            };
            let mut best: Option<(V3, f64)> = None;
            for k in [1.0, 0.5, 0.25, 0.1] {
                let x = add(x0, scale(step, k));
                if let Some(w) = score(&l, x).filter(|&w| w < start - less) {
                    best = Some((x, w));
                    break;
                }
            }
            // otherwise a pattern search along the axes (in the plane for a sliding point),
            // from a quarter of the shortest edge down
            if best.is_none() {
                let mut h = row(&edges, p).iter().map(|&q| norm(sub(l.pts[q], x0))).fold(f64::INFINITY, f64::min) * 0.25;
                let (mut x, mut w) = (x0, start);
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
                        if let Some(v) = score(&l, y).filter(|&v| v < w - less) {
                            (x, w) = (y, v);
                            improved = true;
                        }
                    }
                    if !improved {
                        h *= 0.5;
                    }
                }
                if w < start - less {
                    best = Some((x, w));
                }
            }
            if let Some((x, _)) = best {
                l.apply(p, x);
                moved += 1;
                clock += 1;
                row(&l.pc, p).iter().for_each(|&c| stirred[c] = clock);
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
    use crate::block::{BlockMesh, CellShape};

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

    #[test]
    fn a_skewed_face_is_mended_though_its_angle_is_fine() {
        let mut b = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0, 1.0, 0.2]);
        for side in 0..6 {
            b = b.side(side, &format!("s{side}"), PatchKind::Patch);
        }
        let m = b.build().unwrap();
        // the points of the plane in the middle slide along it, some one way and some the other
        let mut bent = m.clone();
        bent.set_points(m.points().iter().map(|&p| if (p[2] - 0.1).abs() < 1e-9 && (p[0] - 0.5).abs() < 0.3 && (p[1] - 0.5).abs() < 0.3 { add(p, [0.07 * if p[1] > 0.4 { 1.0 } else { -1.0 }, 0.0, 0.0]) } else { p }).collect());
        let skew = |m: &PolyMesh| crate::quality::check(m).max_skewness;
        assert!(skew(&bent) > 0.5);
        assert_eq!(improve_in_box(&bent, 60.0, 60.0, false, 20, &[], ([0.0; 3], [1.0, 1.0, 0.2])).1.moves, 0);
        let (fixed, r) = improve_in_box(&bent, 60.0, 60.0, true, 20, &[], ([0.0; 3], [1.0, 1.0, 0.2]));
        assert!(skew(&fixed) < 0.42 && r.worst_after < 60.0, "{} {r:?}", skew(&fixed));
        assert_eq!((poorness((30.0, 0.4)), poorness((65.0, 0.0))), (30.0, 65.0));
        assert!((poorness((30.0, 0.5)) - 70.0).abs() < 1e-9 && poorness((30.0, f64::INFINITY)) < 80.0);
    }

    #[test]
    fn a_cell_that_is_too_high_over_a_face_comes_down_to_it() {
        let mut b = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]);
        for side in 0..6 {
            b = b.side(side, &format!("s{side}"), PatchKind::Patch);
        }
        let m = b.build().unwrap();
        let near = |v: V3, w: V3| norm(sub(v, w)) < 1e-9;
        // a cell in the middle, and the face under it
        let c = (0..m.n_cells()).find(|&c| near(m.cell_centres()[c], [0.375, 0.375, 0.375])).unwrap();
        let f = m.cell_faces(c).iter().copied().find(|&f| near(m.face_centres()[f], [0.375, 0.375, 0.25])).unwrap();
        let box_ = ([0.0; 3], [1.0; 3]);
        let high = |m: &PolyMesh| m.cell_centres()[c][2] - 0.25;
        let low = lower_in_box(&m, &[(c, f, 0.8)], &[], box_);
        assert!(high(&low) <= 0.8 * high(&m) + 1e-12 && high(&low) > 0.7 * high(&m), "{}", high(&low));
        let four = m.points().iter().zip(low.points()).filter(|(p, q)| !near(**p, **q)).count();
        assert_eq!(four, 4);
        assert!(crate::quality::check(&low).ok());
        // with its far side held it stays
        assert_eq!(lower_in_box(&m, &[(c, f, 0.8)], &m.cell_points(c), box_).points(), m.points());
        // and so it does where that would slant the faces beside it too far
        assert_eq!(lower_in_box(&m, &[(c, f, 0.05)], &[], box_).points(), m.points());
    }

    /// Three layers of thin cells over a flat wall (zmin), twice as thick at x = 1 as at x = 0:
    /// the prism layers of a wall where the stacks are thinned along it.
    fn thin_tapered_block(t: f64) -> PolyMesh {
        let mut b = BlockMesh::new([4, 4, 3], [0.0; 3], [1.0; 3]);
        for side in 0..6 {
            b = b.side(side, &format!("s{side}"), if side == 4 { PatchKind::Wall } else { PatchKind::Patch });
        }
        let mut m = b.build().unwrap();
        let pts: Vec<V3> = m.points().iter().map(|p| [p[0], p[1], p[2] * t * (1.0 + p[0])]).collect();
        m.set_points(pts);
        m
    }

    /// What the pyramids on the faces' planes give for cell `c`: the formula this module used to
    /// have of its own.
    fn pyramids(m: &PolyMesh, c: usize) -> V3 {
        let (fc, fa, own) = (m.face_centres(), m.face_areas(), m.owner());
        let faces = m.cell_faces(c);
        let seen = |f: usize| if own[f] == c { (fc[f], fa[f]) } else { (fc[f], scale(fa[f], -1.0)) };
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
        scale(ctr, 1.0 / vol3)
    }

    /// The optimiser has to see a cell as the mesh does: the thin cells of a tapered stack have
    /// their centre where their faces' centres are, not at their volume centroid.
    #[test]
    fn the_optimiser_sees_each_cell_as_the_mesh_does() {
        for t in [1e-3, 1e-5] {
            let m = thin_tapered_block(t);
            let l = Local::new(&m);
            let mut not_the_pyramids = 0;
            for c in 0..m.n_cells() {
                let (cc, cv) = l.cell_geo(c, &|f| (l.fc[f], l.fa[f]), &|q| l.pts[q]);
                assert_eq!(cc, m.cell_centres()[c], "t = {t}, cell {c}");
                assert_eq!(cv, m.cell_volumes()[c], "t = {t}, cell {c}");
                // more than a tenth of a layer's thickness away from where the pyramids put it
                if norm(sub(cc, pyramids(&m, c))) > 0.1 * t / 3.0 {
                    not_the_pyramids += 1;
                }
            }
            assert!(not_the_pyramids > 0, "t = {t}: no cell of the block is one the pyramids get wrong");
        }
    }

    /// What `improve` reports is what the mesh it returns has: no point of the optimiser's own
    /// geometry is left over that the mesh does not share.
    #[test]
    fn what_the_optimiser_reports_is_what_the_mesh_it_returns_has() {
        let m = thin_tapered_block(1e-3);
        let mut pts = m.points().to_vec();
        // an inner point of the lowest layer pushed sideways: the faces round it go far off orthogonal
        let inner = (0..pts.len())
            .filter(|&p| (pts[p][0] - 0.5).abs() < 1e-9 && (pts[p][1] - 0.5).abs() < 1e-9 && pts[p][2] > 0.0)
            .min_by(|&a, &b| pts[a][2].total_cmp(&pts[b][2]))
            .unwrap();
        pts[inner] = add(pts[inner], [0.06, 0.05, 0.0]);
        let mut bent = m.clone();
        bent.set_points(pts);
        let limit = 10.0;
        let (out, r) = improve(&bent, limit, 30);
        let seen = Local::new(&out);
        let worst = (0..out.n_faces()).map(|f| seen.angle(f)).fold(0.0f64, f64::max);
        let bad = (0..out.n_faces()).filter(|&f| seen.angle(f) > limit).count();
        assert!(r.worst_before > 60.0 && r.moves > 0, "{r:?}");
        assert!(worst < r.worst_before, "{r:?}, the mesh it returns has {worst}");
        assert!((r.worst_after - worst).abs() < 1e-9, "{r:?}, the mesh it returns has {worst}");
        assert_eq!(r.bad_after, bad, "{r:?}");
    }
    /// A block of tetrahedra with its middle point pushed up, so that the tetrahedra round it are
    /// flat where it reaches the top.
    fn flattened_tets() -> PolyMesh {
        let mut b = BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3]);
        b.shape = CellShape::Tet;
        let mut m = b.build().unwrap();
        let mut pts = m.points().to_vec();
        let mid = (0..pts.len()).find(|&p| pts[p].iter().all(|&v| (v - 0.5).abs() < 1e-9)).expect("the middle point");
        pts[mid] = [0.5, 0.5, 0.97];
        m.set_points(pts);
        m
    }

    /// The pass takes a tetrahedron at its centroid, flat ones as well: by the mesh's own rule, and when asked to (the points of
    /// a polyhedral dual are there).
    #[test]
    fn the_centre_of_a_tetrahedron_is_its_centroid() {
        let m = flattened_tets();
        let (mesh, centroid) = (Local::new(&m), Local::with(&m, TetCentre::Centroid));
        let mut flat = 0;
        for c in 0..m.n_cells() {
            let pts: Vec<V3> = m.cell_points(c).into_iter().map(|p| m.points()[p]).collect();
            assert_eq!(pts.len(), 4);
            let mean = scale(pts.iter().fold([0.0; 3], |a, &p| add(a, p)), 0.25);
            assert_eq!(mesh.cc[c], m.cell_centres()[c], "cell {c}");
            for (l, rule) in [(&mesh, "the mesh's rule"), (&centroid, "the centroid")] {
                assert!(norm(sub(l.cc[c], mean)) < 1e-12, "cell {c} by {rule}: centre {:?} against the centroid {mean:?}", l.cc[c]);
            }
            assert!((centroid.cv[c] - m.cell_volumes()[c]).abs() < 1e-12 * (1.0 + m.cell_volumes()[c]), "cell {c}");
            let widest = m.cell_faces(c).iter().map(|&f| norm(m.face_areas()[f])).fold(0.0, f64::max);
            flat += (m.cell_volumes()[c] < 0.02 * widest * widest.sqrt()) as usize;
        }
        assert!(flat > 0, "no tetrahedron of the block is flat");
        // a mesh that is not tetrahedra is the same either way
        let hex = BlockMesh::new([3, 3, 3], [0.0; 3], [1.0; 3]).build().unwrap();
        let (a, b) = (Local::new(&hex), Local::with(&hex, TetCentre::Centroid));
        assert_eq!((a.cc, a.cv), (b.cc, b.cv));
    }

    /// With the centroids the pass leaves a mesh whose tetrahedra are seen at their centroids as
    /// good as it can, and says what it did in the same terms as before.
    #[test]
    fn the_pass_can_work_to_the_centroids_of_the_tetrahedra() {
        let m = flattened_tets();
        let (out, r) = improve_with(&m, 30.0, 30, TetCentre::Centroid);
        let seen = Local::with(&out, TetCentre::Centroid);
        let worst = (0..out.n_faces()).map(|f| seen.angle(f)).fold(0.0f64, f64::max);
        println!("{r:?}, worst {worst}");
        assert!(r.worst_before > 30.0 && r.moves > 0, "{r:?}");
        assert!(worst < r.worst_before, "{r:?}, the mesh it returns has {worst}");
        assert!((r.worst_after - worst).abs() < 1e-9, "{r:?}, the mesh it returns has {worst}");
        assert!(out.cell_volumes().iter().all(|&v| v > 0.0));
        // the default is the mesh's rule: the same call as `improve`
        let (same, rs) = improve_with(&m, 30.0, 30, TetCentre::Mesh);
        let (base, rb) = improve(&m, 30.0, 30);
        assert_eq!(same.points(), base.points());
        assert_eq!(rs, rb);
    }

    #[test]
    fn a_cell_that_leans_as_a_whole_comes_back_as_a_whole() {
        // the eight corners of the cell in the middle all moved the same way
        let m = BlockMesh::new([5, 5, 5], [0.0; 3], [1.0; 3]).build().unwrap();
        let c = (0..m.n_cells()).min_by(|&a, &b| norm(sub(m.cell_centres()[a], [0.5; 3])).total_cmp(&norm(sub(m.cell_centres()[b], [0.5; 3])))).unwrap();
        let mut leaning = m.clone();
        let mut pts = m.points().to_vec();
        let corners = m.cell_points(c);
        corners.iter().for_each(|&p| pts[p] = add(pts[p], [0.13, 0.06, 0.0]));
        leaning.set_points(pts);
        let worst = |m: &PolyMesh| { let l = Local::new(m); (0..m.n_internal_faces()).map(|f| l.angle(f)).fold(0.0, f64::max) };
        let before = worst(&leaning);
        let (out, moves) = shift_in_box(&leaning, 10.0, 20.0, 10, &[], ([0.0; 3], [1.0; 3]));
        assert!(moves > 0 && worst(&out) < 0.6 * before, "{moves}: {before} {}", worst(&out));
        // points that are held stay where they are
        let (out, _) = shift_in_box(&leaning, 10.0, 20.0, 10, &corners, ([0.0; 3], [1.0; 3]));
        assert!(corners.iter().all(|&p| out.points()[p] == leaning.points()[p]));
    }
}
