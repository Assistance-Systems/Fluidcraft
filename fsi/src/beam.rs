// SPDX-License-Identifier: AGPL-3.0-or-later
//! A straight Euler–Bernoulli beam of linear finite elements, for flags, fins, masts and
//! cantilevers.
//!
//! Each node has six unknowns in the beam's own axes (e₁ along the beam from root to tip, e₂
//! the bending `normal`, e₃ = e₁ × e₂): the translations u₁ (axial), u₂, u₃ and the rotations
//! θ₁ (twist), θ₂, θ₃. Axial stretching and twist use linear bar elements (EA, GJ), bending in
//! the two planes uses the cubic Hermite element (EI) with its consistent mass matrix, rotary
//! inertia neglected (Przemieniecki 1968, Theory of Matrix Structural Analysis, ch. 5 and 11;
//! Cook, Malkus, Plesha & Witt 2002, Concepts and Applications of Finite Element Analysis, 4th
//! ed., §2.4 and §11.3). Bending towards e₂ has slope θ₃ = du₂/ds; towards e₃ the slope is
//! −θ₂ = du₃/ds.
//!
//! The wet surface moves with the beam as rigid cross-sections: a point at axial position s and
//! offset r from the axis moves by u(s) + θ(s) × r, with u and θ interpolated by the element's
//! own shape functions. The map reproduces rigid motions exactly, so its transpose takes the
//! fluid's face forces to the beam with their total force and moment, and twisting moments
//! reach the twist unknowns. Displacements are small (linear theory): large rotations of the
//! cross-sections and the stiffening of a stretched beam are not modelled.
//!
//! Supports remove unknowns: a cantilever is clamped at the root; pinned ends hold the
//! translations (and one end the axial motion and twist).

use crate::linalg::gen_eigen;
use crate::structure::{LinearDynamics, StructuralSolver, DEFAULT_RHO_INF, V3};
use crate::transfer::{Mapping, Transfer};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::fsi::{BeamSpec, BeamSupport};

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// The beam's mesh and matrices on all unknowns (6 per node).
#[derive(Clone, Debug)]
pub struct BeamModel {
    pub spec: BeamSpec,
    pub root: V3,
    pub length: f64,
    /// Beam axes: along, the bending normal, and their cross product.
    pub axes: [V3; 3],
    /// Axial position of each node, m.
    pub s: Vec<f64>,
    /// Stiffness and mass on all 6 × nodes unknowns (row-major).
    pub k_full: Vec<f64>,
    pub m_full: Vec<f64>,
    /// The unknowns the supports leave free, in order: these are the generalised displacements.
    pub free: Vec<usize>,
}

impl BeamModel {
    pub fn new(spec: &BeamSpec) -> Result<BeamModel, String> {
        if let Some(p) = spec.problem() {
            return Err(p);
        }
        let l = spec.length();
        let e1 = scale(sub(spec.tip, spec.root), 1.0 / l);
        let n = spec.normal;
        let e2 = sub(n, scale(e1, dot(n, e1)));
        let e2 = scale(e2, 1.0 / norm(e2));
        let e3 = cross(e1, e2);
        let ne = spec.elements;
        let nn = ne + 1;
        let nd = 6 * nn;
        let s: Vec<f64> = (0..nn).map(|i| l * i as f64 / ne as f64).collect();
        let (e, rho, a) = (spec.youngs_modulus, spec.density, spec.area);
        let [i_n, i_s] = spec.second_moment;
        let g = e / (2.0 * (1.0 + spec.poisson_ratio));
        let j = spec.torsion_constant.unwrap_or(i_n + i_s);
        let mut k = vec![0.0; nd * nd];
        let mut m = vec![0.0; nd * nd];
        let add = |mat: &mut Vec<f64>, dofs: &[usize], local: &[f64]| {
            let q = dofs.len();
            for r in 0..q {
                for c in 0..q {
                    mat[dofs[r] * nd + dofs[c]] += local[r * q + c];
                }
            }
        };
        for el in 0..ne {
            let h = s[el + 1] - s[el];
            let (p, q) = (6 * el, 6 * (el + 1));
            // bars: axial (u1) and twist (θ1)
            let bar = |c: f64| vec![c, -c, -c, c];
            let bar_m = |c: f64| vec![2.0 * c, c, c, 2.0 * c];
            add(&mut k, &[p, q], &bar(e * a / h));
            add(&mut m, &[p, q], &bar_m(rho * a * h / 6.0));
            add(&mut k, &[p + 3, q + 3], &bar(g * j / h));
            add(&mut m, &[p + 3, q + 3], &bar_m(rho * (i_n + i_s) * h / 6.0));
            // bending: (u2, θ3) with slope +θ3, and (u3, θ2) with slope −θ2
            for (u, th, ei, sg) in [(1, 5, e * i_n, 1.0), (2, 4, e * i_s, -1.0)] {
                let c = ei / h.powi(3);
                let kb = [12.0, 6.0 * h, -12.0, 6.0 * h, 6.0 * h, 4.0 * h * h, -6.0 * h, 2.0 * h * h, -12.0, -6.0 * h, 12.0, -6.0 * h, 6.0 * h, 2.0 * h * h, -6.0 * h, 4.0 * h * h];
                let mc = rho * a * h / 420.0;
                let mb = [
                    156.0,
                    22.0 * h,
                    54.0,
                    -13.0 * h,
                    22.0 * h,
                    4.0 * h * h,
                    13.0 * h,
                    -3.0 * h * h,
                    54.0,
                    13.0 * h,
                    156.0,
                    -22.0 * h,
                    -13.0 * h,
                    -3.0 * h * h,
                    -22.0 * h,
                    4.0 * h * h,
                ];
                // the slope unknowns carry the sign sg
                let sgn = [1.0, sg, 1.0, sg];
                let kl: Vec<f64> = (0..16).map(|i| c * kb[i] * sgn[i / 4] * sgn[i % 4]).collect();
                let ml: Vec<f64> = (0..16).map(|i| mc * mb[i] * sgn[i / 4] * sgn[i % 4]).collect();
                let dofs = [p + u, p + th, q + u, q + th];
                add(&mut k, &dofs, &kl);
                add(&mut m, &dofs, &ml);
            }
        }
        let last = 6 * ne;
        let fixed: Vec<usize> = match spec.support {
            BeamSupport::Cantilever => (0..6).collect(),
            BeamSupport::ClampedClamped => (0..6).chain(last..last + 6).collect(),
            BeamSupport::PinnedPinned => vec![0, 1, 2, 3, last + 1, last + 2],
            BeamSupport::ClampedPinned => (0..6).chain([last + 1, last + 2]).collect(),
        };
        let free: Vec<usize> = (0..nd).filter(|d| !fixed.contains(d)).collect();
        Ok(BeamModel { spec: spec.clone(), root: spec.root, length: l, axes: [e1, e2, e3], s, k_full: k, m_full: m, free })
    }

    fn reduce(&self, full: &[f64]) -> Vec<f64> {
        let nd = 6 * self.s.len();
        let f = &self.free;
        let n = f.len();
        let mut out = vec![0.0; n * n];
        for (r, &i) in f.iter().enumerate() {
            for (c, &j) in f.iter().enumerate() {
                out[r * n + c] = full[i * nd + j];
            }
        }
        out
    }

    /// Stiffness and mass on the free unknowns.
    pub fn reduced(&self) -> (Vec<f64>, Vec<f64>) {
        (self.reduce(&self.k_full), self.reduce(&self.m_full))
    }

    /// Displacement coefficients of point `x` on every free unknown: the rows of a transfer.
    pub fn point_row(&self, x: V3) -> Vec<(usize, V3)> {
        self.point_row_full(x).into_iter().filter_map(|(d, c)| self.free.binary_search(&d).ok().map(|k| (k, c))).filter(|(_, c)| c.iter().any(|v| *v != 0.0)).collect()
    }

    /// As [`BeamModel::point_row`], on all unknowns (6 per node, supports ignored).
    pub fn point_row_full(&self, x: V3) -> Vec<(usize, V3)> {
        let [e1, e2, e3] = self.axes;
        let rel = sub(x, self.root);
        let s = dot(rel, e1).clamp(0.0, self.length);
        let ne = self.s.len() - 1;
        let el = ((s / self.length * ne as f64).floor() as usize).min(ne - 1);
        let h = self.s[el + 1] - self.s[el];
        let xi = ((s - self.s[el]) / h).clamp(0.0, 1.0);
        let r = sub(rel, scale(e1, s));
        // Hermite shape functions and their slopes d/ds
        let n = [1.0 - 3.0 * xi * xi + 2.0 * xi.powi(3), h * (xi - 2.0 * xi * xi + xi.powi(3)), 3.0 * xi * xi - 2.0 * xi.powi(3), h * (-xi * xi + xi.powi(3))];
        let dn = [(-6.0 * xi + 6.0 * xi * xi) / h, 1.0 - 4.0 * xi + 3.0 * xi * xi, (6.0 * xi - 6.0 * xi * xi) / h, -2.0 * xi + 3.0 * xi * xi];
        let lin = [1.0 - xi, xi];
        let (e1r, e2r, e3r) = (cross(e1, r), cross(e2, r), cross(e3, r));
        let mut full: Vec<(usize, V3)> = vec![];
        for (side, node) in [(0usize, el), (1, el + 1)] {
            let b = 6 * node;
            let w = lin[side];
            full.push((b, scale(e1, w)));
            full.push((b + 3, scale(e1r, w)));
            let (nu, nt) = (2 * side, 2 * side + 1);
            // u2 and θ3 (slope of u2): u = N e2, θ3 = N' → N' (e3 × r)
            full.push((b + 1, add3(scale(e2, n[nu]), scale(e3r, dn[nu]))));
            full.push((b + 5, add3(scale(e2, n[nt]), scale(e3r, dn[nt]))));
            // u3 and θ2 (minus the slope of u3): u3 = N1 u3 − N2 θ2, θ2 = −N1' u3 + N2' θ2
            full.push((b + 2, add3(scale(e3, n[nu]), scale(e2r, -dn[nu]))));
            full.push((b + 4, add3(scale(e3, -n[nt]), scale(e2r, dn[nt]))));
        }
        full
    }

    /// The transfer of points `points`.
    pub fn transfer(&self, points: &[V3]) -> Transfer {
        Transfer { n_dof: self.free.len(), rows: points.iter().map(|&p| self.point_row(p)).collect() }
    }

    /// Metres per unit of each free unknown: 1 for translations, the beam length for rotations.
    pub fn dof_scale(&self) -> Vec<f64> {
        self.free.iter().map(|d| if d % 6 < 3 { 1.0 } else { self.length }).collect()
    }

    /// The tip (or the middle of a beam held at both ends): where the deflection is largest.
    pub fn monitor_point(&self) -> V3 {
        let [e1, ..] = self.axes;
        let at = match self.spec.support {
            BeamSupport::Cantilever => self.length,
            _ => 0.5 * self.length,
        };
        [self.root[0] + e1[0] * at, self.root[1] + e1[1] * at, self.root[2] + e1[2] * at]
    }
}

fn add3(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// The beam as a structural solver.
pub struct Beam {
    pub model: BeamModel,
    pub dynamics: LinearDynamics,
    freqs: Vec<f64>,
}

impl Beam {
    pub fn new(spec: &BeamSpec) -> Result<Beam, String> {
        let model = BeamModel::new(spec)?;
        let (k, m) = model.reduced();
        let n = model.free.len();
        let (vals, _) = gen_eigen(n, &k, &m).map_err(|e| format!("the beam's modes could not be found: {e}"))?;
        let freqs: Vec<f64> = vals.iter().map(|l| l.max(0.0).sqrt() / (2.0 * std::f64::consts::PI)).collect();
        // Rayleigh damping C = a M + b K with the damping ratio in the first two distinct modes
        let z = spec.damping_ratio;
        let c = if z > 0.0 && freqs.len() >= 2 {
            let w1 = 2.0 * std::f64::consts::PI * freqs[0];
            let w2 = freqs.iter().map(|f| 2.0 * std::f64::consts::PI * f).find(|w| *w > 1.0001 * w1).unwrap_or(2.0 * w1);
            let (ra, rb) = (2.0 * z * w1 * w2 / (w1 + w2), 2.0 * z / (w1 + w2));
            (0..n * n).map(|i| ra * m[i] + rb * k[i]).collect()
        } else {
            vec![0.0; n * n]
        };
        let dynamics = LinearDynamics::new(n, m, c, k, DEFAULT_RHO_INF);
        Ok(Beam { model, dynamics, freqs })
    }
}

impl StructuralSolver for Beam {
    fn name(&self) -> String {
        format!("Euler–Bernoulli beam, {} elements", self.model.spec.elements)
    }
    fn dofs(&self) -> usize {
        self.model.free.len()
    }
    fn dof_scale(&self) -> Vec<f64> {
        self.model.dof_scale()
    }
    fn transfer(&self, points: &[V3], _mapping: Mapping) -> Result<Transfer, String> {
        Ok(self.model.transfer(points))
    }
    fn begin_step(&mut self, dt: Option<f64>) -> Result<(), String> {
        self.dynamics.begin_step(dt)
    }
    fn solve(&mut self, forces: &[f64]) -> Result<Vec<f64>, String> {
        self.dynamics.solve(forces)
    }
    fn end_step(&mut self) -> Result<(), String> {
        self.dynamics.end_step();
        Ok(())
    }
    fn displacement(&self) -> Vec<f64> {
        self.dynamics.d.clone()
    }
    fn frequencies(&self) -> Vec<f64> {
        self.freqs.clone()
    }
    fn monitor_point(&self) -> Option<V3> {
        Some(self.model.monitor_point())
    }
    fn save(&self, w: &mut Writer) {
        self.dynamics.save(w)
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.dynamics.load(r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    pub fn spec(support: BeamSupport) -> BeamSpec {
        BeamSpec {
            root: [0.1, 0.2, 0.0],
            tip: [0.1 + 0.8, 0.2 + 0.6, 0.0],
            normal: [0.0, 0.0, 1.0],
            support,
            elements: 10,
            youngs_modulus: 2.0e11,
            poisson_ratio: 0.3,
            density: 7800.0,
            area: 1e-3,
            second_moment: [2e-8, 5e-8],
            torsion_constant: None,
            damping_ratio: 0.0,
        }
    }

    /// Point forces of a uniform line load `q` (N/m along `dir`) on the beam's axis.
    fn line_load(b: &BeamModel, q: f64, dir: V3, n: usize) -> (Vec<V3>, Vec<V3>) {
        let ds = b.length / n as f64;
        let pts = (0..n).map(|i| add3(b.root, scale(b.axes[0], (i as f64 + 0.5) * ds))).collect();
        (pts, vec![scale(dir, q * ds); n])
    }

    #[test]
    fn cantilever_static_deflection_matches_the_exact_formula() {
        // uniform load q: tip deflection q L⁴ / (8 E I), tip slope q L³ / (6 E I)
        let mut b = Beam::new(&spec(BeamSupport::Cantilever)).unwrap();
        let q = 250.0;
        let n_dir = b.model.axes[1];
        let (pts, f) = line_load(&b.model, q, n_dir, 4000);
        let t = b.model.transfer(&pts);
        let gen = t.forces(&f);
        b.begin_step(None).unwrap();
        let d = b.solve(&gen).unwrap();
        let tip = b.model.transfer(&[b.model.monitor_point()]).displacements(&d)[0];
        let ei = 2.0e11 * 2e-8;
        let exact = q * b.model.length.powi(4) / (8.0 * ei);
        let along = dot(tip, n_dir);
        assert!((along - exact).abs() < 1e-5 * exact, "tip {along} vs exact {exact}");
        assert!(dot(tip, b.model.axes[2]).abs() < 1e-12 * exact && dot(tip, b.model.axes[0]).abs() < 1e-12 * exact);
        // sideways: the other second moment
        let side = b.model.axes[2];
        let (pts, f) = line_load(&b.model, q, side, 4000);
        b.begin_step(None).unwrap();
        let d = b.solve(&b.model.transfer(&pts).forces(&f)).unwrap();
        let tip = b.model.transfer(&[b.model.monitor_point()]).displacements(&d)[0];
        let exact = q * b.model.length.powi(4) / (8.0 * 2.0e11 * 5e-8);
        assert!((dot(tip, side) - exact).abs() < 1e-5 * exact);
    }

    #[test]
    fn pinned_beam_deflection_and_cantilever_frequency() {
        // simply supported, uniform load: mid-span 5 q L⁴ / (384 E I)
        let mut b = Beam::new(&spec(BeamSupport::PinnedPinned)).unwrap();
        let (pts, f) = line_load(&b.model, 100.0, b.model.axes[1], 4000);
        b.begin_step(None).unwrap();
        let d = b.solve(&b.model.transfer(&pts).forces(&f)).unwrap();
        let mid = b.model.transfer(&[b.model.monitor_point()]).displacements(&d)[0];
        let exact = 5.0 * 100.0 * b.model.length.powi(4) / (384.0 * 2.0e11 * 2e-8);
        assert!((dot(mid, b.model.axes[1]) - exact).abs() < 1e-5 * exact);
        // cantilever: f₁ = 1.8751² / (2π L²) √(EI / ρA)
        let c = Beam::new(&spec(BeamSupport::Cantilever)).unwrap();
        let f1 = c.frequencies()[0];
        let exact = spec(BeamSupport::Cantilever).first_frequency();
        assert!((f1 - exact).abs() < 1e-4 * exact, "{f1} vs {exact}");
    }

    #[test]
    fn surface_transfer_keeps_force_and_moment() {
        // points off the axis (a flag's surface): the cross-sections move rigidly, so a rigid
        // motion of the beam moves the surface rigidly, and the transposed transfer gives the
        // beam the face forces' total force and moment
        let b = BeamModel::new(&spec(BeamSupport::Cantilever)).unwrap();
        let [e1, e2, e3] = b.axes;
        let mut pts = vec![];
        let mut f = vec![];
        for i in 0..50 {
            for side in [-1.0, 1.0] {
                let s = b.length * (i as f64 + 0.5) / 50.0;
                pts.push(add3(add3(b.root, scale(e1, s)), add3(scale(e2, 0.01 * side), scale(e3, 0.05))));
                f.push(add3(scale(e2, 3.0 * side + s), scale(e3, 1.0 - s)));
            }
        }
        let nd = 6 * b.s.len();
        let gen = |q: &[f64]| -> (f64, f64) {
            // (work of the face forces on the points' motion, work of the generalised forces)
            let (mut wf, mut wg) = (0.0, 0.0);
            for (p, fp) in pts.iter().zip(&f) {
                let row = b.point_row_full(*p);
                let mut u = [0.0; 3];
                for &(d, c) in &row {
                    u = add3(u, scale(c, q[d]));
                    wg += dot(c, *fp) * q[d];
                }
                wf += dot(u, *fp);
            }
            (wf, wg)
        };
        // rigid rotation about e3 through the root
        let phi = 1e-3;
        let q: Vec<f64> = (0..nd)
            .map(|d| match d % 6 {
                1 => phi * b.s[d / 6],
                5 => phi,
                _ => 0.0,
            })
            .collect();
        for p in &pts {
            let mut u = [0.0; 3];
            for (d, c) in b.point_row_full(*p) {
                u = add3(u, scale(c, q[d]));
            }
            let exact = scale(cross(e3, sub(*p, b.root)), phi);
            assert!(norm(sub(u, exact)) < 1e-14, "{u:?} vs {exact:?}");
        }
        let moment: V3 = pts.iter().zip(&f).fold([0.0; 3], |m, (p, fp)| add3(m, cross(sub(*p, b.root), *fp)));
        let (wf, wg) = gen(&q);
        assert!((wg / phi - dot(moment, e3)).abs() < 1e-10 * dot(moment, e3).abs(), "{} vs {}", wg / phi, dot(moment, e3));
        assert!((wf - wg).abs() < 1e-14);
        // rigid twist about the axis and translation along e2
        let twist: Vec<f64> = (0..nd).map(|d| if d % 6 == 3 { phi } else { 0.0 }).collect();
        assert!((gen(&twist).1 / phi - dot(moment, e1)).abs() < 1e-10 * dot(moment, e1).abs().max(1e-9));
        let shift: Vec<f64> = (0..nd).map(|d| if d % 6 == 1 { 1.0 } else { 0.0 }).collect();
        let total: f64 = f.iter().map(|fp| dot(*fp, e2)).sum();
        assert!((gen(&shift).1 - total).abs() < 1e-10 * total.abs());
    }
}
