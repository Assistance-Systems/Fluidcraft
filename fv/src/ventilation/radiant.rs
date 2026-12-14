// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a point in a room sees of the surfaces round it: each boundary face weighted by the solid
//! angle it fills as seen from the point, for the mean radiant temperature without a radiation
//! model.
//!
//! The mean radiant temperature of a small black sphere at a point among black surfaces is
//! T_r⁴ = Σ F_i T_i⁴, with the angle factor F_i = Ω_i / 4π of surface i (ISO 7726:1998, annex B,
//! for a sphere). Here the surfaces are the boundary faces of the mesh:
//!
//! * near faces exactly: a face is a fan of triangles about its centre, and a triangle with
//!   corners r₁, r₂, r₃ (from the point) fills the solid angle Ω of
//!   tan(Ω/2) = r₁·(r₂ × r₃) / (r₁r₂r₃ + (r₁·r₂)r₃ + (r₁·r₃)r₂ + (r₂·r₃)r₁)
//!   (Van Oosterom & Strackee 1983, *The solid angle of a plane triangle*, IEEE Trans. Biomed.
//!   Eng. BME-30(2), 125–126);
//! * far faces in groups, from a binary tree of the faces: a group farther away than five times
//!   its radius counts as one (the opening criterion of Barnes & Hut 1986, *A hierarchical
//!   O(N log N) force-calculation algorithm*, Nature 324, 446–449). Each face fills
//!   Ω_i ≈ A_i·r_i/|r_i|³; about the group's centre, at r from the point, the faces at
//!   r_i = r + δ_i fill together
//!
//!   ```text
//!   Ω ≈ A·r/|r|³ + tr M/|r|³ − 3 rᵀM r/|r|⁵,   A = Σ A_i,  M = Σ A_i ⊗ δ_i
//!   ```
//!
//!   (Taylor's expansion to first order in δ: a group that turns round a corner is then as
//!   accurate as a flat one). What is left is of second order, (radius/distance)², a few tenths
//!   of a per cent in the weights: hundredths of a kelvin in the mean radiant temperature.
//!
//! On a 2D mesh (one cell thick) the room is a long one: each boundary face is a strip along z,
//! which fills twice its plane angle θ = atan2(|a × b|, a·b) seen from the point, so the plane
//! angles weight the faces (Σ θ = 2π; far groups with the kernel A·r/|r|²).
//!
//! The faces are counted with the sign of A·r, positive for a face seen from the room side, and
//! the weights are normalised by their sum (4π, or 2π in 2D, in a closed room). Nothing is
//! hidden behind anything: in a room that is not convex, the far side of an obstacle counts
//! against the wall behind it, which is exact while the two are equally warm.

use crate::{FvMesh, V3};
use fluidcraft_mesh::geom::{cross, dot, norm, sub};

/// A group of faces counts as one when the point is farther from its centre than this many
/// times its radius.
const FAR: f64 = 5.0;
/// Faces in a leaf of the tree.
const LEAF: usize = 8;

/// A node of the tree: the faces `start..end` (in tree order).
#[derive(Clone, Debug)]
struct Node {
    centre: V3,
    radius: f64,
    start: usize,
    end: usize,
    children: Option<[usize; 2]>,
}

/// Σ e_i A_i and Σ e_i A_i ⊗ δ_i over a node's faces (δ_i from the node's centre), for values
/// e_i on the faces.
#[derive(Clone, Copy, Debug, Default)]
pub struct Moments {
    a: V3,
    m: [V3; 3],
}

/// The boundary faces a point sees, ready to weight values on them by solid angle.
#[derive(Clone, Debug)]
pub struct SurfaceView {
    planar: bool,
    /// Boundary face index (face − first boundary face) of each surface face, in tree order.
    pub faces: Vec<usize>,
    centre: Vec<V3>,
    /// Area vector (2D: in-plane normal times the edge's length).
    area: Vec<V3>,
    /// 3D: the face's corners; 2D: the two ends of its edge in the xy plane.
    corners: Vec<Vec<V3>>,
    nodes: Vec<Node>,
    /// The nodes' moments with every value one.
    geometry: Vec<Moments>,
}

/// Solid angle of the triangle (a, b, c) seen from the origin, unsigned.
fn triangle(a: V3, b: V3, c: V3) -> f64 {
    let (la, lb, lc) = (norm(a), norm(b), norm(c));
    let num = dot(a, cross(b, c)).abs();
    let den = la * lb * lc + dot(a, b) * lc + dot(a, c) * lb + dot(b, c) * la;
    2.0 * num.atan2(den)
}

impl SurfaceView {
    /// The faces `faces` (boundary face indices) of `m`; `planar` for a 2D mesh, whose z extent
    /// is its thickness. None without faces.
    pub fn new(m: &FvMesh, faces: &[usize], planar: bool) -> Option<SurfaceView> {
        if faces.is_empty() {
            return None;
        }
        let ni = m.n_internal();
        let (fc, sf, pts) = (m.mesh.face_centres(), m.mesh.face_areas(), m.mesh.points());
        let (lo, hi) = m.mesh.bounds();
        let thickness = (hi[2] - lo[2]).max(1e-300);
        let mut centre = Vec::with_capacity(faces.len());
        let mut area = Vec::with_capacity(faces.len());
        let mut corners = Vec::with_capacity(faces.len());
        for &b in faces {
            let f = b + ni;
            if planar {
                let c = [fc[f][0], fc[f][1], 0.0];
                let a = [sf[f][0] / thickness, sf[f][1] / thickness, 0.0];
                let len = norm(a);
                let t = if len > 0.0 {
                    [-a[1] / len, a[0] / len, 0.0]
                } else {
                    [0.0; 3]
                };
                let end = |s: f64| {
                    [
                        c[0] + s * 0.5 * len * t[0],
                        c[1] + s * 0.5 * len * t[1],
                        0.0,
                    ]
                };
                corners.push(vec![end(-1.0), end(1.0)]);
                centre.push(c);
                area.push(a);
            } else {
                centre.push(fc[f]);
                area.push(sf[f]);
                corners.push(m.mesh.face(f).iter().map(|&p| pts[p]).collect());
            }
        }
        let mut v = SurfaceView {
            planar,
            faces: faces.to_vec(),
            centre,
            area,
            corners,
            nodes: vec![],
            geometry: vec![],
        };
        let mut order: Vec<usize> = (0..faces.len()).collect();
        v.split(&mut order, 0);
        // the faces in tree order
        v.faces = order.iter().map(|&i| v.faces[i]).collect();
        v.centre = order.iter().map(|&i| v.centre[i]).collect();
        v.area = order.iter().map(|&i| v.area[i]).collect();
        let mut corners = std::mem::take(&mut v.corners);
        v.corners = order
            .iter()
            .map(|&i| std::mem::take(&mut corners[i]))
            .collect();
        v.geometry = v.sums(&vec![1.0; v.faces.len()]);
        Some(v)
    }

    /// Build the node over the faces `order` (at `offset` in the whole order) and those below
    /// it; returns its index.
    fn split(&mut self, order: &mut [usize], offset: usize) -> usize {
        let weight = |i: usize| norm(self.area[i]).max(1e-300);
        let total: f64 = order.iter().map(|&i| weight(i)).sum();
        let mut centre = [0.0; 3];
        for &i in order.iter() {
            for (k, ck) in centre.iter_mut().enumerate() {
                *ck += self.centre[i][k] * weight(i) / total;
            }
        }
        let reach = |i: usize| {
            self.corners[i]
                .iter()
                .map(|p| norm(sub(*p, self.centre[i])))
                .fold(0.0, f64::max)
        };
        let radius = order
            .iter()
            .map(|&i| norm(sub(self.centre[i], centre)) + reach(i))
            .fold(0.0, f64::max);
        let id = self.nodes.len();
        self.nodes.push(Node {
            centre,
            radius,
            start: offset,
            end: offset + order.len(),
            children: None,
        });
        if order.len() > LEAF {
            // halve along the longest side of the centres' box
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &i in order.iter() {
                for k in 0..3 {
                    lo[k] = lo[k].min(self.centre[i][k]);
                    hi[k] = hi[k].max(self.centre[i][k]);
                }
            }
            let axis = (0..3)
                .max_by(|&a, &b| (hi[a] - lo[a]).total_cmp(&(hi[b] - lo[b])))
                .unwrap_or(0);
            let half = order.len() / 2;
            let centres = &self.centre;
            order.select_nth_unstable_by(half, |&a, &b| {
                centres[a][axis].total_cmp(&centres[b][axis])
            });
            let (left, right) = order.split_at_mut(half);
            let l = self.split(left, offset);
            let r = self.split(right, offset + half);
            self.nodes[id].children = Some([l, r]);
        }
        id
    }

    /// The angle (2D: plane angle) face `i` fills seen from `p`, with the sign of A·r.
    fn exact(&self, i: usize, p: V3) -> f64 {
        let c = sub(self.centre[i], p);
        let side = dot(self.area[i], c);
        if side == 0.0 {
            return 0.0;
        }
        let k = &self.corners[i];
        let angle = if self.planar {
            let (a, b) = (sub(k[0], p), sub(k[1], p));
            (a[0] * b[1] - a[1] * b[0])
                .abs()
                .atan2(a[0] * b[0] + a[1] * b[1])
        } else {
            (0..k.len())
                .map(|j| triangle(sub(k[j], p), sub(k[(j + 1) % k.len()], p), c))
                .sum()
        };
        angle.copysign(side)
    }

    /// The angle a far group with moments `mo` fills at `r` from the point.
    fn far(&self, mo: &Moments, r: V3) -> f64 {
        let d2 = dot(r, r);
        let trace = mo.m[0][0] + mo.m[1][1] + mo.m[2][2];
        let rmr: f64 = (0..3).map(|j| r[j] * dot(mo.m[j], r)).sum();
        if self.planar {
            (dot(mo.a, r) + trace) / d2 - 2.0 * rmr / (d2 * d2)
        } else {
            let d3 = d2 * d2.sqrt();
            (dot(mo.a, r) + trace) / d3 - 3.0 * rmr / (d3 * d2)
        }
    }

    /// The moments of every node for values `e` (one per face, in tree order), for
    /// [`SurfaceView::mean`].
    pub fn sums(&self, e: &[f64]) -> Vec<Moments> {
        let mut out = vec![Moments::default(); self.nodes.len()];
        // children come after their parents
        for n in (0..self.nodes.len()).rev() {
            let node = &self.nodes[n];
            let mut mo = Moments::default();
            let mut add = |a: V3, d: V3, m: Option<&[V3; 3]>| {
                for j in 0..3 {
                    mo.a[j] += a[j];
                    for k in 0..3 {
                        mo.m[j][k] += a[j] * d[k] + m.map_or(0.0, |m| m[j][k]);
                    }
                }
            };
            match node.children {
                // a child's moments moved to this node's centre
                Some(kids) => {
                    for ch in kids {
                        add(
                            out[ch].a,
                            sub(self.nodes[ch].centre, node.centre),
                            Some(&out[ch].m),
                        );
                    }
                }
                None => {
                    for (i, ei) in (node.start..node.end).zip(&e[node.start..node.end]) {
                        add(
                            self.area[i].map(|x| x * ei),
                            sub(self.centre[i], node.centre),
                            None,
                        );
                    }
                }
            }
            out[n] = mo;
        }
        out
    }

    /// Σ ω_i e_i and Σ ω_i over the faces seen from `p`, with the solid angle (2D: plane angle)
    /// ω_i of each; `sums` from [`SurfaceView::sums`] of `e`.
    pub fn angles(&self, p: V3, e: &[f64], sums: &[Moments], stack: &mut Vec<usize>) -> (f64, f64) {
        let p = if self.planar { [p[0], p[1], 0.0] } else { p };
        let (mut num, mut den) = (0.0, 0.0);
        stack.clear();
        stack.push(0);
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n];
            let r = sub(node.centre, p);
            if norm(r) > FAR * node.radius {
                den += self.far(&self.geometry[n], r);
                num += self.far(&sums[n], r);
                continue;
            }
            match node.children {
                Some([l, r]) => {
                    stack.push(l);
                    stack.push(r);
                }
                None => {
                    for (i, ei) in (node.start..node.end).zip(&e[node.start..node.end]) {
                        let w = self.exact(i, p);
                        den += w;
                        num += w * ei;
                    }
                }
            }
        }
        (num, den)
    }

    /// The mean of values `e` (one per face, in tree order; `sums` from [`SurfaceView::sums`])
    /// over the faces seen from `p`, each weighted by its solid angle (2D: plane angle); None
    /// where the weights add up to nothing.
    pub fn mean(&self, p: V3, e: &[f64], sums: &[Moments], stack: &mut Vec<usize>) -> Option<f64> {
        let (num, den) = self.angles(p, e, sums, stack);
        (den > 0.0).then(|| num / den)
    }

    /// The share of the view from `p` that the faces with `pick` fill (tests and notes).
    pub fn share(&self, p: V3, pick: impl Fn(usize) -> bool) -> Option<f64> {
        let e: Vec<f64> = self
            .faces
            .iter()
            .map(|&b| if pick(b) { 1.0 } else { 0.0 })
            .collect();
        let sums = self.sums(&e);
        self.mean(p, &e, &sums, &mut Vec::new())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;
    use fluidcraft_mesh::PatchKind;
    use std::f64::consts::PI;

    fn boundary(m: &FvMesh) -> Vec<usize> {
        let ni = m.n_internal();
        m.mesh
            .patches()
            .iter()
            .filter(|p| p.kind != PatchKind::Empty)
            .flat_map(|p| p.faces())
            .map(|f| f - ni)
            .collect()
    }

    fn patch_of(m: &FvMesh, name: &str) -> impl Fn(usize) -> bool {
        let ni = m.n_internal();
        let r = m.mesh.patch(name).unwrap().faces();
        move |b| r.contains(&(b + ni))
    }

    #[test]
    fn a_box_is_seen_whole_and_its_walls_in_their_solid_angles() {
        let m = FvMesh::new(
            BlockMesh::new([16, 16, 16], [0.0; 3], [1.0; 3])
                .build()
                .unwrap(),
        );
        let v = SurfaceView::new(&m, &boundary(&m), false).unwrap();
        // the solid angles add up to 4π anywhere inside, with far groups taken whole
        let e = vec![1.0; v.faces.len()];
        let sums = v.sums(&e);
        for p in [
            [0.5, 0.5, 0.5],
            [0.1, 0.8, 0.3],
            [0.02, 0.5, 0.97],
            [0.9, 0.9, 0.9],
        ] {
            let (num, den) = v.angles(p, &e, &sums, &mut vec![]);
            assert!((den / (4.0 * PI) - 1.0).abs() < 5e-3, "{p:?}: {den}");
            assert!((num / den - 1.0).abs() < 1e-12);
        }
        // from the centre each side fills a sixth
        let x0 = patch_of(&m, "xmin");
        let sixth = v.share([0.5; 3], &x0).unwrap();
        assert!((sixth - 1.0 / 6.0).abs() < 1e-3, "{sixth}");
        // just off a wall's middle the wall fills 4 asin(ab / √((a² + 4h²)(b² + 4h²))) of the
        // 4π, nearly half
        let h: f64 = 0.03;
        let exact = 4.0 * (1.0 / (1.0 + 4.0 * h * h)).asin() / (4.0 * PI);
        let got = v.share([h, 0.5, 0.5], &x0).unwrap();
        assert!((got - exact).abs() < 2e-3, "{got} against {exact}");
        // and over its corner a quarter of that: the a × b rectangle seen from above its corner
        // fills asin(ab / √((a² + h²)(b² + h²)))
        let quarter = (1.0 / (1.0 + h * h)).asin() / (4.0 * PI);
        let got = v.share([h, 1e-9, 1e-9], &x0).unwrap();
        assert!((got - quarter).abs() < 2e-3, "{got} against {quarter}");
    }

    #[test]
    fn a_2d_room_is_seen_in_plane_angles() {
        let m = FvMesh::new(
            BlockMesh::new_2d(30, 20, [0.0, 0.0], [3.0, 2.0], 0.1)
                .build()
                .unwrap(),
        );
        let v = SurfaceView::new(&m, &boundary(&m), true).unwrap();
        // from the middle of a 3 × 2 room the floor fills 2 atan(1.5 / 1) of the 2π
        let floor = patch_of(&m, "ymin");
        let want = 2.0 * (1.5f64).atan() / (2.0 * PI);
        let got = v.share([1.5, 1.0, 0.05], &floor).unwrap();
        assert!((got - want).abs() < 2e-3, "{got} against {want}");
        // close to the floor, nearly half the view
        assert!(v.share([1.5, 0.01, 0.05], &floor).unwrap() > 0.49);
        let e = vec![1.0; v.faces.len()];
        let (_, den) = v.angles([2.2, 0.3, 0.0], &e, &v.sums(&e), &mut vec![]);
        assert!((den / (2.0 * PI) - 1.0).abs() < 5e-3, "{den}");
    }
}
