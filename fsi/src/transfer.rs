// SPDX-License-Identifier: AGPL-3.0-or-later
//! Load and displacement transfer across the wet surface.
//!
//! A [`Transfer`] says how each point of the fluid's wet surface (a face centre or a mesh
//! point) moves with the structure's generalised displacements q: u_p = Σ_k c_pk q_k, with a
//! vector c_pk per point and unknown. The loads go the other way with the transpose:
//! Q_k = Σ_p c_pk · F_p. Using the transpose makes the transfer conservative: the work the
//! fluid's face forces do on the surface's motion equals the work the generalised forces do on
//! q (Farhat, Lesoinne & Le Tallec 1998, Comput. Methods Appl. Mech. Engrg. 157:95–114). When
//! the map moves the surface rigidly for a rigid motion of the structure (constants and
//! straight-line fields are reproduced), total force and moment are kept as well.
//!
//! For structures known at nodes (a modal model, an external FE model) the map comes from
//! interpolating the node displacements to each point:
//!
//! - [`Mapping::Rbf`]: radial basis functions with a linear polynomial over the nearest nodes
//!   (Beckert & Wendland 2001, Aerosp. Sci. Technol. 5:125–134), Wendland's C2 function
//!   (Wendland 1995, Adv. Comput. Math. 4:389–396). The polynomial reproduces constants and
//!   linear fields exactly, so the transposed load transfer keeps the total force and moment.
//!   Where the nodes lie on a line or in a plane, the linear part is kept only along it.
//! - [`Mapping::Nearest`]: each point takes its nearest node's displacement; keeps the total
//!   force, not the moment.

pub use fluidcraft_case::fsi::Mapping;

use crate::linalg::{sym_eigen, Lu};
use crate::structure::V3;

/// Nodes a point's radial basis stencil uses.
pub const RBF_STENCIL: usize = 16;

/// How points move with a structure's generalised displacements.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Transfer {
    pub n_dof: usize,
    /// For each point, the unknowns it moves with and the displacement per unit of each.
    pub rows: Vec<Vec<(usize, V3)>>,
}

impl Transfer {
    /// Displacement of every point for generalised displacements `q`.
    pub fn displacements(&self, q: &[f64]) -> Vec<V3> {
        self.rows
            .iter()
            .map(|row| {
                let mut u = [0.0; 3];
                for &(k, c) in row {
                    for i in 0..3 {
                        u[i] += c[i] * q[k];
                    }
                }
                u
            })
            .collect()
    }

    /// Generalised forces of point forces `f` (the transpose).
    pub fn forces(&self, f: &[V3]) -> Vec<f64> {
        let mut q = vec![0.0; self.n_dof];
        for (row, fp) in self.rows.iter().zip(f) {
            for &(k, c) in row {
                q[k] += c[0] * fp[0] + c[1] * fp[1] + c[2] * fp[2];
            }
        }
        q
    }

    /// The transfer of a structure with three translations per node (unknown 3 i + c is node
    /// i's displacement along axis c), from interpolation weights of the points on the nodes.
    pub fn from_weights(n_nodes: usize, weights: &[Vec<(usize, f64)>]) -> Transfer {
        let rows = weights
            .iter()
            .map(|w| {
                let mut row = Vec::with_capacity(3 * w.len());
                for &(j, wj) in w {
                    for c in 0..3 {
                        let mut v = [0.0; 3];
                        v[c] = wj;
                        row.push((3 * j + c, v));
                    }
                }
                row
            })
            .collect();
        Transfer { n_dof: 3 * n_nodes, rows }
    }

    /// This transfer through a change of unknowns q = Φ η, Φ row-major n_dof × `n_new`: the
    /// points then move with η (e.g. modal amplitudes).
    pub fn compose(&self, phi: &[f64], n_new: usize) -> Transfer {
        assert_eq!(phi.len(), self.n_dof * n_new);
        let rows = self
            .rows
            .iter()
            .map(|row| {
                (0..n_new)
                    .map(|m| {
                        let mut v = [0.0; 3];
                        for &(k, c) in row {
                            let p = phi[k * n_new + m];
                            for i in 0..3 {
                                v[i] += c[i] * p;
                            }
                        }
                        (m, v)
                    })
                    .filter(|(_, v)| v.iter().any(|x| *x != 0.0))
                    .collect()
            })
            .collect();
        Transfer { n_dof: n_new, rows }
    }
}

/// Wendland's C2 function φ(r) = (1 − r)⁴ (4 r + 1) for r < 1, zero beyond (r = distance over
/// support radius): positive definite in three dimensions, twice continuously differentiable.
pub fn wendland_c2(r: f64) -> f64 {
    if r >= 1.0 {
        0.0
    } else {
        let a = 1.0 - r;
        a * a * a * a * (4.0 * r + 1.0)
    }
}

fn dist2(a: V3, b: V3) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)
}

/// The `k` nodes nearest to `p`, nearest first.
pub fn nearest(nodes: &[V3], p: V3, k: usize) -> Vec<usize> {
    let mut d: Vec<(f64, usize)> = nodes.iter().enumerate().map(|(i, &x)| (dist2(x, p), i)).collect();
    let k = k.min(d.len());
    if k == 0 {
        return vec![];
    }
    d.select_nth_unstable_by(k - 1, |a, b| a.0.total_cmp(&b.0));
    d.truncate(k);
    d.sort_by(|a, b| a.0.total_cmp(&b.0));
    d.into_iter().map(|(_, i)| i).collect()
}

/// A linear polynomial basis for a cloud of points: the constant, and the coordinates along
/// the cloud's principal directions that it actually spans (scaled to its extent), so points on
/// a line or in a plane still give a solvable system.
#[derive(Clone, Debug)]
pub struct PolyBasis {
    centre: V3,
    axes: Vec<V3>,
}

impl PolyBasis {
    pub fn new(points: &[V3]) -> PolyBasis {
        let n = points.len().max(1) as f64;
        let mut c = [0.0; 3];
        for p in points {
            for i in 0..3 {
                c[i] += p[i] / n;
            }
        }
        let mut cov = [0.0; 9];
        for p in points {
            let d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
            for i in 0..3 {
                for j in 0..3 {
                    cov[3 * i + j] += d[i] * d[j] / n;
                }
            }
        }
        let (vals, vecs) = sym_eigen(3, &cov);
        let top = vals.iter().fold(0.0f64, |m, v| m.max(*v));
        let mut axes = vec![];
        // at most points − 1 directions: each needs a point off the others
        for k in (0..3).rev() {
            if axes.len() + 1 >= points.len() {
                break;
            }
            if vals[k] > 1e-10 * top && top > 0.0 {
                let s = vals[k].sqrt();
                axes.push([vecs[k] / s, vecs[3 + k] / s, vecs[6 + k] / s]);
            }
        }
        PolyBasis { centre: c, axes }
    }

    /// Number of terms (1 to 4).
    pub fn len(&self) -> usize {
        1 + self.axes.len()
    }

    pub fn is_empty(&self) -> bool {
        false
    }

    pub fn eval(&self, x: V3) -> Vec<f64> {
        let d = [x[0] - self.centre[0], x[1] - self.centre[1], x[2] - self.centre[2]];
        std::iter::once(1.0).chain(self.axes.iter().map(|a| a[0] * d[0] + a[1] * d[1] + a[2] * d[2])).collect()
    }
}

/// Interpolation weights of `points` on `nodes`: for each point, (node, weight) pairs whose
/// weighted node values give the value at the point.
pub fn weights(nodes: &[V3], points: &[V3], mapping: Mapping) -> Result<Vec<Vec<(usize, f64)>>, String> {
    if nodes.is_empty() {
        return Err("the structure has no interface nodes".into());
    }
    match mapping {
        Mapping::Nearest => Ok(points.iter().map(|&p| vec![(nearest(nodes, p, 1)[0], 1.0)]).collect()),
        Mapping::Rbf => points.iter().map(|&p| rbf_weights(nodes, p, RBF_STENCIL)).collect(),
    }
}

/// Weights of point `p` from a local radial basis interpolation on its `k` nearest nodes.
pub fn rbf_weights(nodes: &[V3], p: V3, k: usize) -> Result<Vec<(usize, f64)>, String> {
    let st = nearest(nodes, p, k);
    let x: Vec<V3> = st.iter().map(|&i| nodes[i]).collect();
    let n = x.len();
    // a point on a node takes that node (also when nodes coincide)
    if dist2(x[0], p) <= 1e-24 * (1.0 + dist2(x[n - 1], p)) {
        return Ok(vec![(st[0], 1.0)]);
    }
    let far = dist2(x[n - 1], p).sqrt();
    let spread = x.iter().map(|&a| x.iter().map(|&b| dist2(a, b)).fold(0.0, f64::max)).fold(0.0, f64::max).sqrt();
    let radius = 2.0 * far.max(spread).max(1e-300);
    let poly = PolyBasis::new(&x);
    let m = poly.len();
    let size = n + m;
    let mut a = vec![0.0; size * size];
    for i in 0..n {
        for j in 0..n {
            a[i * size + j] = wendland_c2(dist2(x[i], x[j]).sqrt() / radius);
        }
        let pi = poly.eval(x[i]);
        for (t, v) in pi.iter().enumerate() {
            a[i * size + n + t] = *v;
            a[(n + t) * size + i] = *v;
        }
    }
    let lu = Lu::new(size, a).map_err(|e| format!("the radial basis interpolation failed ({e}): two interface nodes may be at the same place"))?;
    let mut b: Vec<f64> = x.iter().map(|&xi| wendland_c2(dist2(xi, p).sqrt() / radius)).collect();
    b.extend(poly.eval(p));
    let w = lu.solve(&b);
    Ok(st.iter().zip(&w[..n]).map(|(&i, &wi)| (i, wi)).filter(|(_, wi)| *wi != 0.0).collect())
}

/// Total force and moment about the origin of forces `f` at points `x`.
pub fn resultant(x: &[V3], f: &[V3]) -> (V3, V3) {
    let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
    for (p, q) in x.iter().zip(f) {
        for i in 0..3 {
            force[i] += q[i];
        }
        moment[0] += p[1] * q[2] - p[2] * q[1];
        moment[1] += p[2] * q[0] - p[0] * q[2];
        moment[2] += p[0] * q[1] - p[1] * q[0];
    }
    (force, moment)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A curved plate of nodes and a denser, offset cloud of fluid points with forces on them.
    fn plate() -> (Vec<V3>, Vec<V3>, Vec<V3>) {
        let mut nodes = vec![];
        for i in 0..8 {
            for j in 0..5 {
                let (x, y) = (i as f64 * 0.1, j as f64 * 0.1);
                nodes.push([x, y, 0.05 * (3.0 * x).sin()]);
            }
        }
        let mut pts = vec![];
        let mut f = vec![];
        for i in 0..30 {
            for j in 0..17 {
                let (x, y) = (0.7 * i as f64 / 29.0, 0.4 * j as f64 / 16.0);
                pts.push([x, y, 0.05 * (3.0 * x).sin() + 0.003]);
                f.push([0.1 * y, -0.3 + x, 1.0 + x * y]);
            }
        }
        (nodes, pts, f)
    }

    #[test]
    fn rbf_load_transfer_conserves_force_and_moment() {
        let (nodes, pts, f) = plate();
        let t = Transfer::from_weights(nodes.len(), &weights(&nodes, &pts, Mapping::Rbf).unwrap());
        let q = t.forces(&f);
        let nf: Vec<V3> = (0..nodes.len()).map(|i| [q[3 * i], q[3 * i + 1], q[3 * i + 2]]).collect();
        let (f0, m0) = resultant(&pts, &f);
        let (f1, m1) = resultant(&nodes, &nf);
        for i in 0..3 {
            assert!((f0[i] - f1[i]).abs() < 1e-9 * f0[i].abs().max(1.0), "force {i}: {} vs {}", f0[i], f1[i]);
            assert!((m0[i] - m1[i]).abs() < 1e-9 * m0[i].abs().max(1.0), "moment {i}: {} vs {}", m0[i], m1[i]);
        }
        // and a rigid translation plus rotation of the nodes moves the points rigidly
        let w = [0.01, -0.02, 0.03];
        let q: Vec<f64> = nodes.iter().flat_map(|x| [0.1 + w[1] * x[2] - w[2] * x[1], -0.2 + w[2] * x[0] - w[0] * x[2], 0.3 + w[0] * x[1] - w[1] * x[0]]).collect();
        for (p, u) in pts.iter().zip(t.displacements(&q)) {
            let exact = [0.1 + w[1] * p[2] - w[2] * p[1], -0.2 + w[2] * p[0] - w[0] * p[2], 0.3 + w[0] * p[1] - w[1] * p[0]];
            for i in 0..3 {
                assert!((u[i] - exact[i]).abs() < 1e-12, "{u:?} vs {exact:?}");
            }
        }
    }

    #[test]
    fn nearest_keeps_the_force_and_nodes_on_a_line_still_work() {
        let (nodes, pts, f) = plate();
        let t = Transfer::from_weights(nodes.len(), &weights(&nodes, &pts, Mapping::Nearest).unwrap());
        let q = t.forces(&f);
        let total: f64 = (0..nodes.len()).map(|i| q[3 * i + 2]).sum();
        let (f0, _) = resultant(&pts, &f);
        assert!((total - f0[2]).abs() < 1e-9);
        // collinear nodes (a beam's axis): linear along the line is still exact
        let line: Vec<V3> = (0..6).map(|i| [i as f64 * 0.2, 0.0, 0.0]).collect();
        let w = rbf_weights(&line, [0.53, 0.0, 0.0], 16).unwrap();
        let x: f64 = w.iter().map(|(i, wi)| wi * line[*i][0]).sum();
        let one: f64 = w.iter().map(|(_, wi)| wi).sum();
        assert!((x - 0.53).abs() < 1e-12 && (one - 1.0).abs() < 1e-12);
    }
}
