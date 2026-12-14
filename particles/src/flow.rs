// SPDX-License-Identifier: AGPL-3.0-or-later
//! The flow the particles move in: the fluid velocity at any point of a cell, its gradient, the
//! fluid's acceleration and vorticity, and the turbulence of a RANS model.
//!
//! The velocity at a particle is the cell value carried to the particle by the cell's gradient,
//! u(x) = u_c + ∇u_c · (x − x_c), kept between the smallest and largest value of the cell and its
//! face neighbours (no new extremes, as limited reconstructions do). The gradient is the weighted
//! least-squares fit over the face neighbours (weights 1/|d|²), with the no-slip walls as
//! neighbours at rest; on a 2D mesh the out-of-plane part is left out.

use crate::physics::Fluid;
use fluidcraft_case::field::{FieldSource, MeshView};
use fluidcraft_mesh::geom::{add, dot, sub, V3};
use fluidcraft_mesh::PolyMesh;
use rayon::prelude::*;

/// C_μ of the k-ε model (ε = C_μ k ω for k-ω models).
pub const C_MU: f64 = 0.09;

/// The carrier flow on a polyhedral mesh.
#[derive(Clone, Debug)]
pub struct CarrierFlow {
    pub fluid: Fluid,
    /// m/s²
    pub gravity: V3,
    /// Cell velocities, m/s.
    pub velocity: Vec<V3>,
    /// ∇u per cell: `grad[c][i]` is the gradient of component i.
    grad: Vec<[V3; 3]>,
    lo: Vec<V3>,
    hi: Vec<V3>,
    /// ∂u/∂t per cell (transient runs).
    dudt: Option<Vec<V3>>,
    /// Turbulent kinetic energy and its dissipation rate per cell.
    turbulence: Option<(Vec<f64>, Vec<f64>)>,
    /// The gas's temperature, vapour and heat properties, for droplets that heat up and
    /// evaporate (None: the evaporation settings' fixed gas).
    pub gas: Option<crate::droplet::GasField>,
}

impl CarrierFlow {
    /// The flow `velocity` (one vector per cell of `mesh`); `walls[p]` says whether patch p is a
    /// no-slip wall (the fluid there is at rest).
    pub fn new(mesh: &PolyMesh, velocity: Vec<V3>, walls: &[bool], fluid: Fluid, gravity: V3) -> CarrierFlow {
        let n = mesh.n_cells();
        assert_eq!(velocity.len(), n, "one velocity per cell");
        let cc = mesh.cell_centres();
        let fc = mesh.face_centres();
        let (own, nei) = (mesh.owner(), mesh.neighbour());
        // least-squares sums per cell: A = Σ w d dᵀ, b_i = Σ w Δu_i d
        let mut a = vec![[0.0f64; 6]; n];
        let mut b = vec![[[0.0f64; 3]; 3]; n];
        let mut lo = velocity.clone();
        let mut hi = velocity.clone();
        let add_pair = |c: usize, d: V3, du: V3, a: &mut [[f64; 6]], b: &mut [[[f64; 3]; 3]]| {
            let w = 1.0 / dot(d, d).max(1e-300);
            let s = &mut a[c];
            s[0] += w * d[0] * d[0];
            s[1] += w * d[0] * d[1];
            s[2] += w * d[0] * d[2];
            s[3] += w * d[1] * d[1];
            s[4] += w * d[1] * d[2];
            s[5] += w * d[2] * d[2];
            for i in 0..3 {
                for k in 0..3 {
                    b[c][i][k] += w * du[i] * d[k];
                }
            }
        };
        for f in 0..mesh.n_internal_faces() {
            let (o, nb) = (own[f], nei[f]);
            let d = sub(cc[nb], cc[o]);
            let du = sub(velocity[nb], velocity[o]);
            add_pair(o, d, du, &mut a, &mut b);
            add_pair(nb, d, du, &mut a, &mut b);
            for k in 0..3 {
                lo[o][k] = lo[o][k].min(velocity[nb][k]);
                hi[o][k] = hi[o][k].max(velocity[nb][k]);
                lo[nb][k] = lo[nb][k].min(velocity[o][k]);
                hi[nb][k] = hi[nb][k].max(velocity[o][k]);
            }
        }
        for (pi, p) in mesh.patches().iter().enumerate() {
            if !walls.get(pi).copied().unwrap_or(false) {
                continue;
            }
            for f in p.faces() {
                let o = own[f];
                let d = sub(fc[f], cc[o]);
                let du = sub([0.0; 3], velocity[o]);
                add_pair(o, d, du, &mut a, &mut b);
                for k in 0..3 {
                    lo[o][k] = lo[o][k].min(0.0);
                    hi[o][k] = hi[o][k].max(0.0);
                }
            }
        }
        let grad = a
            .par_iter()
            .zip(b.par_iter())
            .map(|(s, rhs)| {
                // regularised so a 2D mesh (no spread across the plane) gives no gradient across it
                let tr = s[0] + s[3] + s[5];
                let e = 1e-12 * tr + 1e-300;
                let m = [[s[0] + e, s[1], s[2]], [s[1], s[3] + e, s[4]], [s[2], s[4], s[5] + e]];
                match inverse(m) {
                    Some(inv) => [0, 1, 2].map(|i| mul(&inv, rhs[i])),
                    None => [[0.0; 3]; 3],
                }
            })
            .collect();
        CarrierFlow { fluid, gravity, velocity, grad, lo, hi, dudt: None, turbulence: None, gas: None }
    }

    /// With the turbulence of a RANS model: k (m²/s²) and ε (m²/s³) per cell.
    pub fn with_turbulence(mut self, k: Vec<f64>, epsilon: Vec<f64>) -> CarrierFlow {
        if k.len() == self.velocity.len() && epsilon.len() == self.velocity.len() {
            self.turbulence = Some((k, epsilon));
        }
        self
    }

    /// With the gas's temperature and vapour (droplet heating and evaporation).
    pub fn with_gas(mut self, gas: crate::droplet::GasField) -> CarrierFlow {
        self.gas = Some(gas);
        self
    }

    /// With the change of the velocity since `old` (the previous time step's cell velocities)
    /// over `dt` seconds, for the fluid's acceleration in a transient run.
    pub fn with_previous(mut self, old: &[V3], dt: f64) -> CarrierFlow {
        if old.len() == self.velocity.len() && dt > 0.0 {
            self.dudt = Some(self.velocity.iter().zip(old).map(|(u, o)| [0, 1, 2].map(|k| (u[k] - o[k]) / dt)).collect());
        }
        self
    }

    /// The flow of zone `zone` of a solver's fields: its velocity and, with a RANS model, k and ε
    /// (from ω when the model gives that). Err when the zone is not a polyhedral mesh or has no
    /// velocity.
    pub fn from_source(src: &dyn FieldSource, zone: usize, walls: &[bool], fluid: Fluid, gravity: V3) -> Result<CarrierFlow, String> {
        let MeshView::Poly { mesh, .. } = src.mesh_view(zone) else {
            return Err("particles are tracked on polyhedral (finite-volume) meshes only".into());
        };
        let n = mesh.n_cells();
        let u = src.cell_values(zone, "Velocity").ok_or("the flow has no velocity field")?;
        if u.len() != 3 * n {
            return Err("the velocity field does not fit the mesh".into());
        }
        let velocity: Vec<V3> = u.as_chunks::<3>().0.to_vec();
        let flow = CarrierFlow::new(mesh, velocity, walls, fluid, gravity);
        let k = src.cell_values(zone, "Turbulent kinetic energy").map(|v| v.into_owned());
        let eps = src.cell_values(zone, "Turbulent dissipation rate").map(|v| v.into_owned()).or_else(|| {
            let w = src.cell_values(zone, "Specific dissipation rate")?;
            let k = k.as_ref()?;
            Some(k.iter().zip(w.iter()).map(|(k, w)| C_MU * k * w).collect())
        });
        Ok(match (k, eps) {
            (Some(k), Some(e)) => flow.with_turbulence(k, e),
            _ => flow,
        })
    }

    pub fn n_cells(&self) -> usize {
        self.velocity.len()
    }

    /// The fluid velocity at `x` in cell `c` of `mesh`.
    pub fn velocity_at(&self, mesh: &PolyMesh, c: usize, x: V3) -> V3 {
        let r = sub(x, mesh.cell_centres()[c]);
        let g = &self.grad[c];
        [0, 1, 2].map(|i| (self.velocity[c][i] + dot(g[i], r)).clamp(self.lo[c][i], self.hi[c][i]))
    }

    /// The fluid's acceleration Du/Dt = ∂u/∂t + (u·∇)u in cell `c`.
    pub fn acceleration(&self, c: usize) -> V3 {
        let u = self.velocity[c];
        let g = &self.grad[c];
        let conv = [dot(g[0], u), dot(g[1], u), dot(g[2], u)];
        match &self.dudt {
            Some(d) => add(d[c], conv),
            None => conv,
        }
    }

    /// Vorticity ∇ × u in cell `c`.
    pub fn vorticity(&self, c: usize) -> V3 {
        let g = &self.grad[c];
        [g[2][1] - g[1][2], g[0][2] - g[2][0], g[1][0] - g[0][1]]
    }

    /// k and ε in cell `c`, when the run has a RANS model and there is turbulence there.
    pub fn turbulence(&self, c: usize) -> Option<(f64, f64)> {
        let (k, e) = self.turbulence.as_ref()?;
        let (k, e) = (k[c], e[c]);
        (k > 0.0 && e > 0.0 && k.is_finite() && e.is_finite()).then_some((k, e))
    }

    pub fn is_turbulent(&self) -> bool {
        self.turbulence.is_some()
    }

    /// Mean turbulent kinetic energy over the cells (0 without a RANS model).
    pub fn mean_k(&self) -> f64 {
        self.turbulence.as_ref().map_or(0.0, |(k, _)| k.iter().sum::<f64>() / k.len().max(1) as f64)
    }
}

fn mul(m: &[[f64; 3]; 3], v: [f64; 3]) -> V3 {
    [dot(m[0], v), dot(m[1], v), dot(m[2], v)]
}

fn inverse(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let c = |r: usize, k: usize| {
        let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
        let (k1, k2) = ((k + 1) % 3, (k + 2) % 3);
        m[r1][k1] * m[r2][k2] - m[r1][k2] * m[r2][k1]
    };
    let det = m[0][0] * c(0, 0) + m[0][1] * c(0, 1) + m[0][2] * c(0, 2);
    if !det.is_finite() || det.abs() <= 1e-300 {
        return None;
    }
    // inverse = cofactor matrix transposed / det
    Some([[c(0, 0) / det, c(1, 0) / det, c(2, 0) / det], [c(0, 1) / det, c(1, 1) / det, c(2, 1) / det], [c(0, 2) / det, c(1, 2) / det, c(2, 2) / det]])
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::{BlockMesh, CellShape};

    const AIR: Fluid = Fluid { density: 1.2, viscosity: 1.8e-5 };

    #[test]
    fn linear_flows_are_reproduced() {
        // u = (1 + 2y, 3z, 0.5 x): exact gradients on any mesh away from the boundary
        let m = BlockMesh::new([6, 6, 6], [0.0; 3], [1.0; 3]).shape(CellShape::Tet).distort(0.2).build().unwrap();
        let f = |x: V3| [1.0 + 2.0 * x[1], 3.0 * x[2], 0.5 * x[0]];
        let u = m.cell_centres().iter().map(|c| f(*c)).collect();
        let flow = CarrierFlow::new(&m, u, &vec![false; m.patches().len()], AIR, [0.0; 3]);
        let mut checked = 0;
        for c in 0..m.n_cells() {
            let x = m.cell_centres()[c];
            if x.iter().any(|v| *v < 0.2 || *v > 0.8) {
                continue;
            }
            checked += 1;
            let p = add(x, [0.01, -0.01, 0.005]);
            let got = flow.velocity_at(&m, c, p);
            let want = f(p);
            for k in 0..3 {
                assert!((got[k] - want[k]).abs() < 1e-9, "{got:?} {want:?}");
            }
            // vorticity of this field: (∂w/∂y − ∂v/∂z, ∂u/∂z − ∂w/∂x, ∂v/∂x − ∂u/∂y) = (−3, −0.5, −2)
            let w = flow.vorticity(c);
            assert!((w[0] + 3.0).abs() < 1e-9 && (w[1] + 0.5).abs() < 1e-9 && (w[2] + 2.0).abs() < 1e-9, "{w:?}");
            // (u·∇)u
            let u = f(x);
            let a = flow.acceleration(c);
            let want = [2.0 * u[1], 3.0 * u[2], 0.5 * u[0]];
            assert!((0..3).all(|k| (a[k] - want[k]).abs() < 1e-9), "{a:?} {want:?}");
        }
        assert!(checked > 10);
    }

    #[test]
    fn no_new_extremes_near_walls() {
        let m = BlockMesh::new([4, 4, 4], [0.0; 3], [1.0; 3]).side(2, "floor", fluidcraft_mesh::PatchKind::Wall).build().unwrap();
        let u: Vec<V3> = m.cell_centres().iter().map(|c| [c[1], 0.0, 0.0]).collect();
        let walls: Vec<bool> = m.patches().iter().map(|p| p.name == "floor").collect();
        let flow = CarrierFlow::new(&m, u, &walls, AIR, [0.0; 3]);
        let c = (0..m.n_cells()).find(|&c| m.cell_centres()[c][1] < 0.2).unwrap();
        // at the wall itself the velocity is not below zero, and not above the cell's neighbours
        let v = flow.velocity_at(&m, c, [m.cell_centres()[c][0], -0.1, m.cell_centres()[c][2]]);
        assert!(v[0] >= 0.0 && v[0] < 0.2, "{v:?}");
    }
}
