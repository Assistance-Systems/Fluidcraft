// SPDX-License-Identifier: AGPL-3.0-or-later
//! Surface-to-surface radiation through a transparent fluid: view factors by ray casting and
//! the radiosity balance of diffuse gray surfaces.
//!
//! Every wall face and every opening face is a surface i of area A_i. The view factor F_ij is
//! the share of the radiation leaving i diffusely that reaches j. It is counted here by casting
//! rays from points spread over face i into directions with the cosine distribution of diffuse
//! emission and finding the first face each one hits; symmetry planes mirror rays and travel
//! on. On a 2D mesh the geometry is the plane's: rays move in the xy plane over the side faces
//! as line segments, which is the same as mirroring them in the empty front and back without
//! end. The counted factors are made reciprocal and to sum to one per surface (A_i F_ij =
//! A_j F_ji and Σ_j F_ij = 1, the laws of view factors) by averaging the exchange areas A_i F_ij
//! with their transposes and scaling them symmetrically.
//!
//! With the view factors, the radiosity J (all radiation leaving a surface, W/m²) of diffuse
//! gray surfaces of emissivity ε obeys
//!
//! ```text
//! J_i = ε_i σ T_i⁴ + (1 − ε_i) H_i,    H_i = Σ_j F_ij J_j
//! ```
//!
//! and the net radiative flux from surface i into the enclosure is q_i = J_i − H_i =
//! ε_i (σ T_i⁴ − H_i). Openings are black surfaces at their radiation temperature.
//!
//! Sources: Modest, *Radiative Heat Transfer* (3rd ed., 2013), the chapters on view factors and
//! on radiative exchange between gray, diffuse surfaces (the radiosity method); Siegel & Howell,
//! *Thermal Radiation Heat Transfer*, the same topics; Möller & Trumbore (1997), "Fast, minimum
//! storage ray-triangle intersection", J. Graphics Tools 2(1), 21–28 (the ray–triangle test).

use super::{Surface, SIGMA};
use crate::{FvMesh, PatchKind, V3};
use fluidcraft_mesh::geom::{cross, dot, norm, sub};
use std::f64::consts::PI;

/// Rays cast from each surface face for its view factors, by default.
pub const RAYS: usize = 512;

/// Surface-to-surface radiation on the boundary of a mesh.
#[derive(Clone, Debug)]
pub struct S2s {
    /// The boundary faces that exchange radiation (walls and openings), by boundary face index.
    pub faces: Vec<usize>,
    /// Their areas, m².
    pub area: Vec<f64>,
    /// View factors: row i holds (j, F_ij) with j indexing `faces`.
    pub view: Vec<Vec<(u32, f64)>>,
    /// Radiosity of each surface face, W/m².
    pub j: Vec<f64>,
    /// Stop when the radiosities change by less than this (relative).
    pub tolerance: f64,
    pub max_iter: usize,
    started: bool,
}

/// A piece of the boundary rays can hit: a triangle (3D) or a segment in the xy plane (2D).
#[derive(Clone, Copy, Debug)]
struct Piece {
    p: [V3; 3],
    /// Index into the surface faces, or None for a mirror (a symmetry plane).
    surface: Option<u32>,
    /// Unit normal (for mirrors).
    n: V3,
}

impl S2s {
    /// View factors of the walls and openings of `m` (patch kinds in `surfaces`) from `rays`
    /// rays per face.
    pub fn new(m: &FvMesh, surfaces: &[Surface], rays: usize) -> Result<S2s, String> {
        let ni = m.n_internal();
        let nb = m.mesh.n_faces() - ni;
        let sf = m.mesh.face_areas();
        let two_d = m.mesh.patches().iter().any(|p| p.kind == PatchKind::Empty && !p.faces().is_empty());
        let mut faces = vec![];
        let mut slot = vec![u32::MAX; nb];
        for b in 0..nb {
            if matches!(surfaces[m.face_patch[b]], Surface::Wall { .. } | Surface::Open { .. }) {
                slot[b] = faces.len() as u32;
                faces.push(b);
            }
        }
        let area: Vec<f64> = faces.iter().map(|&b| norm(sf[b + ni])).collect();
        // the pieces rays can hit
        let mut pieces = vec![];
        for b in 0..nb {
            let f = b + ni;
            let surface = match surfaces[m.face_patch[b]] {
                Surface::Empty => continue,
                Surface::Symmetry => None,
                _ => Some(slot[b]),
            };
            let a = norm(sf[f]);
            let n = [sf[f][0] / a, sf[f][1] / a, sf[f][2] / a];
            let pts: Vec<V3> = m.mesh.face(f).iter().map(|&p| m.mesh.points()[p]).collect();
            if two_d {
                let (lo, hi) = segment(&pts).ok_or_else(|| format!("boundary face {f} is not a side face of a 2D mesh"))?;
                pieces.push(Piece { p: [lo, hi, hi], surface, n });
            } else {
                for k in 1..pts.len().saturating_sub(1) {
                    pieces.push(Piece { p: [pts[0], pts[k], pts[k + 1]], surface, n });
                }
            }
        }
        let bvh = Bvh::new(&pieces, two_d);
        let mut view = Vec::with_capacity(faces.len());
        for (i, &b) in faces.iter().enumerate() {
            let f = b + ni;
            let a = norm(sf[f]);
            // into the fluid: against the outward normal
            let n_in = [-sf[f][0] / a, -sf[f][1] / a, -sf[f][2] / a];
            let (t1, t2) = frame(n_in);
            let pts: Vec<V3> = m.mesh.face(f).iter().map(|&p| m.mesh.points()[p]).collect();
            let mut hits = vec![0u32; 0];
            let mut lost = 0usize;
            let tris = fan(&pts);
            let total: f64 = tris.iter().map(|t| t.1).sum::<f64>().max(1e-300);
            for r in 0..rays {
                let [u1, u2, u3, u4] = r4(r);
                // a point on the face (area-weighted triangle of the fan)
                let mut pick = u1 * total;
                let mut tri = tris[tris.len() - 1].0;
                for t in &tris {
                    if pick <= t.1 {
                        tri = t.0;
                        break;
                    }
                    pick -= t.1;
                }
                let (mut s, mut t) = (u2, u3);
                if s + t > 1.0 {
                    (s, t) = (1.0 - s, 1.0 - t);
                }
                let mut o = [0.0; 3];
                for k in 0..3 {
                    o[k] = tri[0][k] + s * (tri[1][k] - tri[0][k]) + t * (tri[2][k] - tri[0][k]);
                }
                // a cosine-distributed direction (Malley: uniform on the disc, lifted)
                let rr = ((r as f64 + 0.5) / rays as f64).sqrt();
                let phi = 2.0 * PI * u4;
                let (x, y) = (rr * phi.cos(), rr * phi.sin());
                let z = (1.0 - rr * rr).max(0.0).sqrt();
                let mut d = [0.0; 3];
                for k in 0..3 {
                    d[k] = x * t1[k] + y * t2[k] + z * n_in[k];
                }
                if two_d {
                    d[2] = 0.0;
                    let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
                    if l < 1e-12 {
                        continue;
                    }
                    d = [d[0] / l, d[1] / l, 0.0];
                }
                match trace(&bvh, &pieces, o, d, i as u32, two_d) {
                    Some(j) => hits.push(j),
                    None => lost += 1,
                }
            }
            hits.sort_unstable();
            let n_hit = hits.len().max(1) as f64;
            let mut row: Vec<(u32, f64)> = vec![];
            for j in hits {
                match row.last_mut() {
                    Some(last) if last.0 == j => last.1 += 1.0 / n_hit,
                    _ => row.push((j, 1.0 / n_hit)),
                }
            }
            let _ = lost;
            view.push(row);
        }
        let view = reciprocal(&view, &area);
        Ok(S2s { j: vec![0.0; faces.len()], faces, area, view, tolerance: 1e-8, max_iter: 2000, started: false })
    }

    /// Solve the radiosities with boundary face temperatures `tw` (walls; openings use their
    /// own). Fills, per boundary face, the net flux into the fluid `q` (W/m²) and the
    /// coefficients `coeff` of q = a σ T_w⁴ − b. Returns the iterations and the last change.
    pub fn solve(&mut self, m: &FvMesh, surfaces: &[Surface], tw: &[f64], q: &mut [f64], coeff: &mut [[f64; 2]]) -> (usize, f64) {
        let ns = self.faces.len();
        let mut eps = vec![1.0; ns];
        let mut eb = vec![0.0; ns];
        for (i, &b) in self.faces.iter().enumerate() {
            match surfaces[m.face_patch[b]] {
                Surface::Wall { emissivity } => {
                    eps[i] = emissivity;
                    eb[i] = SIGMA * tw[b].powi(4);
                }
                Surface::Open { temperature } => eb[i] = SIGMA * temperature.powi(4),
                _ => {}
            }
        }
        if !self.started {
            self.j.copy_from_slice(&eb);
            self.started = true;
        }
        let top = eb.iter().fold(0.0f64, |a, v| a.max(*v)).max(1e-300);
        let (mut it, mut change) = (0, f64::INFINITY);
        while it < self.max_iter && change > self.tolerance {
            it += 1;
            change = 0.0;
            for i in 0..ns {
                let h: f64 = self.view[i].iter().map(|&(j, f)| f * self.j[j as usize]).sum();
                let new = eps[i] * eb[i] + (1.0 - eps[i]) * h;
                change = change.max((new - self.j[i]).abs() / top);
                self.j[i] = new;
            }
        }
        q.iter_mut().for_each(|v| *v = 0.0);
        coeff.iter_mut().for_each(|v| *v = [0.0; 2]);
        for (i, &b) in self.faces.iter().enumerate() {
            let h: f64 = self.view[i].iter().map(|&(j, f)| f * self.j[j as usize]).sum();
            q[b] = eps[i] * (eb[i] - h);
            coeff[b] = [eps[i], eps[i] * h];
        }
        (it, change)
    }

    /// Carry on from radiosities set from outside (a checkpoint).
    pub(crate) fn resume(&mut self) {
        self.started = true;
    }

    /// The view factor from surface face `i` to surface face `j` (indices into `faces`).
    pub fn factor(&self, i: usize, j: usize) -> f64 {
        self.view[i].iter().find(|x| x.0 as usize == j).map_or(0.0, |x| x.1)
    }
}

/// The two ends of a side face of a one-cell-thick 2D mesh, projected on the xy plane (z = 0).
fn segment(pts: &[V3]) -> Option<(V3, V3)> {
    let mut ends: Vec<V3> = vec![];
    for p in pts {
        let q = [p[0], p[1], 0.0];
        if !ends.iter().any(|e| (e[0] - q[0]).abs() + (e[1] - q[1]).abs() < 1e-12 * (1.0 + q[0].abs() + q[1].abs())) {
            ends.push(q);
        }
    }
    (ends.len() == 2).then(|| (ends[0], ends[1]))
}

/// A face's fan of triangles with their areas.
fn fan(pts: &[V3]) -> Vec<([V3; 3], f64)> {
    let mut c = [0.0; 3];
    for p in pts {
        for k in 0..3 {
            c[k] += p[k] / pts.len() as f64;
        }
    }
    (0..pts.len())
        .map(|k| {
            let (a, b) = (pts[k], pts[(k + 1) % pts.len()]);
            ([c, a, b], 0.5 * norm(cross(sub(a, c), sub(b, c))))
        })
        .collect()
}

/// Two unit vectors that make a right-handed frame with unit vector `n`.
fn frame(n: V3) -> (V3, V3) {
    let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let t1 = cross(n, a);
    let l = norm(t1);
    let t1 = [t1[0] / l, t1[1] / l, t1[2] / l];
    (t1, cross(n, t1))
}

/// Point `r` of a four-dimensional low-discrepancy sequence in [0, 1)⁴ (the additive recurrence
/// with the powers of the generalised golden ratio, Roberts 2018).
fn r4(r: usize) -> [f64; 4] {
    // the real root of x⁵ = x + 1
    const G: f64 = 1.167_303_978_261_418_7;
    let mut out = [0.0; 4];
    let mut a = 1.0;
    for o in out.iter_mut() {
        a /= G;
        *o = (0.5 + a * r as f64).fract();
    }
    out
}

/// Follow a ray from `o` along `d` (unit) off surface `from`, mirroring at symmetry planes:
/// the surface it ends on.
fn trace(bvh: &Bvh, pieces: &[Piece], mut o: V3, mut d: V3, from: u32, two_d: bool) -> Option<u32> {
    let mut skip = Some(from);
    let mut skip_piece = usize::MAX;
    for _ in 0..64 {
        let (k, t) = bvh.nearest(pieces, o, d, two_d, skip, skip_piece)?;
        let p = &pieces[k];
        match p.surface {
            Some(j) => return Some(j),
            None => {
                for (oi, di) in o.iter_mut().zip(&d) {
                    *oi += t * di;
                }
                let dn = dot(d, p.n);
                for (di, ni) in d.iter_mut().zip(&p.n) {
                    *di -= 2.0 * dn * ni;
                }
                skip = None;
                skip_piece = k;
            }
        }
    }
    None
}

/// Exchange areas made symmetric and scaled so each surface's factors sum to one.
fn reciprocal(view: &[Vec<(u32, f64)>], area: &[f64]) -> Vec<Vec<(u32, f64)>> {
    let n = view.len();
    let mut e: Vec<(u32, u32, f64)> = vec![];
    for (i, row) in view.iter().enumerate() {
        for &(j, f) in row {
            let s = 0.5 * area[i] * f;
            e.push((i as u32, j, s));
            e.push((j, i as u32, s));
        }
    }
    e.sort_unstable_by_key(|x| (x.0, x.1));
    let mut rows: Vec<Vec<(u32, f64)>> = vec![vec![]; n];
    for (i, j, s) in e {
        let r = &mut rows[i as usize];
        match r.last_mut() {
            Some(last) if last.0 == j => last.1 += s,
            _ => r.push((j, s)),
        }
    }
    // symmetric scaling: S_ij ← S_ij √(r_i r_j) with r_i = A_i / Σ_j S_ij
    for _ in 0..200 {
        let r: Vec<f64> = rows
            .iter()
            .zip(area)
            .map(|(row, a)| {
                let s: f64 = row.iter().map(|x| x.1).sum();
                if s > 0.0 {
                    a / s
                } else {
                    1.0
                }
            })
            .collect();
        let worst = r.iter().fold(0.0f64, |w, x| w.max((x - 1.0).abs()));
        for (i, row) in rows.iter_mut().enumerate() {
            for x in row.iter_mut() {
                x.1 *= (r[i] * r[x.0 as usize]).sqrt();
            }
        }
        if worst < 1e-12 {
            break;
        }
    }
    for (row, a) in rows.iter_mut().zip(area) {
        for x in row.iter_mut() {
            x.1 /= a;
        }
    }
    rows
}

/// A bounding-volume hierarchy over the pieces.
struct Bvh {
    nodes: Vec<Node>,
    /// Piece indices, leaves own contiguous runs.
    items: Vec<usize>,
}

struct Node {
    lo: V3,
    hi: V3,
    /// Leaf: first item and count; inner: children.
    first: usize,
    count: usize,
    left: usize,
    right: usize,
}

impl Bvh {
    fn new(pieces: &[Piece], two_d: bool) -> Bvh {
        let mut items: Vec<usize> = (0..pieces.len()).collect();
        let mut nodes = vec![];
        let corners = |p: &Piece| if two_d { vec![p.p[0], p.p[1]] } else { p.p.to_vec() };
        fn build(nodes: &mut Vec<Node>, items: &mut [usize], first: usize, pieces: &[Piece], corners: &dyn Fn(&Piece) -> Vec<V3>) -> usize {
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            let (mut clo, mut chi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &i in items.iter() {
                let c = corners(&pieces[i]);
                let mut mid = [0.0; 3];
                for p in &c {
                    for k in 0..3 {
                        lo[k] = lo[k].min(p[k]);
                        hi[k] = hi[k].max(p[k]);
                        mid[k] += p[k] / c.len() as f64;
                    }
                }
                for k in 0..3 {
                    clo[k] = clo[k].min(mid[k]);
                    chi[k] = chi[k].max(mid[k]);
                }
            }
            let id = nodes.len();
            nodes.push(Node { lo, hi, first, count: items.len(), left: 0, right: 0 });
            if items.len() <= 4 {
                return id;
            }
            let axis = (0..3).max_by(|&a, &b| (chi[a] - clo[a]).total_cmp(&(chi[b] - clo[b]))).unwrap_or(0);
            let key = |i: &usize| {
                let c = corners(&pieces[*i]);
                c.iter().map(|p| p[axis]).sum::<f64>() / c.len() as f64
            };
            items.sort_by(|a, b| key(a).total_cmp(&key(b)));
            let half = items.len() / 2;
            let (l, r) = items.split_at_mut(half);
            let left = build(nodes, l, first, pieces, corners);
            let right = build(nodes, r, first + half, pieces, corners);
            nodes[id].left = left;
            nodes[id].right = right;
            nodes[id].count = 0;
            id
        }
        if !pieces.is_empty() {
            build(&mut nodes, &mut items, 0, pieces, &corners);
        }
        Bvh { nodes, items }
    }

    /// The nearest piece hit by the ray beyond a small distance, skipping pieces of surface
    /// `skip` and piece `skip_piece` (where the ray starts), with the distance.
    fn nearest(&self, pieces: &[Piece], o: V3, d: V3, two_d: bool, skip: Option<u32>, skip_piece: usize) -> Option<(usize, f64)> {
        if self.nodes.is_empty() {
            return None;
        }
        let inv = d.map(|x| if x.abs() > 1e-300 { 1.0 / x } else { 1e300_f64.copysign(x) });
        let mut best: Option<(usize, f64)> = None;
        let mut stack = vec![0usize];
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n];
            let limit = best.map_or(f64::INFINITY, |b| b.1);
            if !slab(node, o, inv, limit, two_d) {
                continue;
            }
            if node.count > 0 {
                for &i in &self.items[node.first..node.first + node.count] {
                    let p = &pieces[i];
                    if i == skip_piece || (skip.is_some() && p.surface == skip) {
                        continue;
                    }
                    let hit = if two_d { hit_segment(p, o, d) } else { hit_triangle(p, o, d) };
                    if let Some(t) = hit {
                        if t < limit && best.is_none_or(|b| t < b.1) {
                            best = Some((i, t));
                        }
                    }
                }
            } else {
                stack.push(node.left);
                stack.push(node.right);
            }
        }
        best
    }
}

/// Whether the ray meets the node's box before `limit`.
fn slab(node: &Node, o: V3, inv: V3, limit: f64, two_d: bool) -> bool {
    let (mut t0, mut t1) = (0.0f64, limit);
    for k in 0..if two_d { 2 } else { 3 } {
        let (a, b) = ((node.lo[k] - o[k]) * inv[k], (node.hi[k] - o[k]) * inv[k]);
        let (a, b) = if a < b { (a, b) } else { (b, a) };
        t0 = t0.max(a - 1e-12);
        t1 = t1.min(b + 1e-12);
        if t0 > t1 {
            return false;
        }
    }
    true
}

/// Möller–Trumbore: the distance along the ray to the triangle, if it hits.
fn hit_triangle(p: &Piece, o: V3, d: V3) -> Option<f64> {
    let e1 = sub(p.p[1], p.p[0]);
    let e2 = sub(p.p[2], p.p[0]);
    let h = cross(d, e2);
    let a = dot(e1, h);
    if a.abs() < 1e-300 {
        return None;
    }
    let f = 1.0 / a;
    let s = sub(o, p.p[0]);
    let u = f * dot(s, h);
    let tol = 1e-9;
    if !(-tol..=1.0 + tol).contains(&u) {
        return None;
    }
    let qv = cross(s, e1);
    let v = f * dot(d, qv);
    if v < -tol || u + v > 1.0 + tol {
        return None;
    }
    let t = f * dot(e2, qv);
    (t > 1e-12).then_some(t)
}

/// The distance along a ray in the xy plane to the segment, if it hits.
fn hit_segment(p: &Piece, o: V3, d: V3) -> Option<f64> {
    let (a, b) = (p.p[0], p.p[1]);
    let e = [b[0] - a[0], b[1] - a[1]];
    let den = d[0] * e[1] - d[1] * e[0];
    if den.abs() < 1e-300 {
        return None;
    }
    let w = [a[0] - o[0], a[1] - o[1]];
    let t = (w[0] * e[1] - w[1] * e[0]) / den;
    let u = (w[0] * d[1] - w[1] * d[0]) / den;
    let tol = 1e-9;
    (t > 1e-12 && (-tol..=1.0 + tol).contains(&u)).then_some(t)
}
