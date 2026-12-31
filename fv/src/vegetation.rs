// SPDX-License-Identifier: AGPL-3.0-or-later
//! Trees, hedges and other plants in the wind: the solver side of
//! [`fluidcraft_case::vegetation::Vegetation`]. The plants are not meshed; in the cells their
//! crowns fill they act on the momentum, on the turbulence and on the heat.
//!
//! # Momentum
//!
//! Per unit mass of fluid the leaves push back with
//!
//! ```text
//! f = −C_d a |u| u
//! ```
//!
//! (a the leaf area density, C_d their drag coefficient without the ½), all of it on the matrix
//! diagonal: a crown takes speed out of the flow and can never push it the other way, however
//! coarse the mesh or dense the leaves. Across a crown that fills a channel the pressure falls by
//! ρ C_d a u² per metre.
//!
//! The mesh does not follow the crowns, and a crown is often only a few cells wide. So a cell
//! takes the mean of C_d a over its volume: one that a crown fills in part takes the part's
//! leaves, and every crown keeps its leaf area wherever the cells lie, a hedge thinner than a
//! cell too ([`share_out`]).
//!
//! # Turbulence
//!
//! The k-ε and k-ω models take the work of the leaves' wakes and the eddies that break up on the
//! leaves ([`Canopy`]):
//!
//! ```text
//! S_k = C_d a (β_p |u|³ − β_d |u| k)
//! S_ε = C_d a (C_ε4 β_p |u|³ ε/k − C_ε5 β_d |u| ε)
//! S_ω = C_d a ((C_ε4 − 1) β_p |u|³/k − (C_ε5 − 1) β_d |u|) ω
//! ```
//!
//! The ω form is the ε form through ω = ε/(β* k): dω/dt = ω (S_ε/ε − S_k/k). Sources of a
//! quantity are explicit and its sinks implicit, so k, ε and ω stay positive. Constants: Green
//! (1992, PHOENICS J. Comput. Fluid Dyn. Appl. 5, 294–312), Liu, Chen, Black & Novak (1996,
//! Boundary-Layer Meteorol. 77, 21–44), Katul, Mahrt, Poggi & Sanz (2004, Boundary-Layer
//! Meteorol. 113, 81–109), as Viana Parente Lopes, Palma & Silva Lopes list them (2021, J. Fluid
//! Mech. 910, A7).
//!
//! The standard k-ε, RNG, realizable k-ε, k-ω, k-ω SST (with transition too) and EARSM models
//! take these terms ([`crate::turbulence::RansModel::set_canopies`]). The others keep the drag
//! alone: Spalart–Allmaras has no k, the Reynolds stress and elliptic-blending models would need
//! terms of their own, and a large-eddy or detached-eddy simulation makes the crowns' eddies
//! itself. The run's output says so.
//!
//! In a uniform forest much deeper than its drag length these equations have an exact solution,
//! with a wind that falls off exponentially below the treetops as Inoue (1963, J. Meteorol. Soc.
//! Japan 41, 317–326) describes it; `fv/tests/vegetation.rs` derives it and checks the solver
//! against it.
//!
//! # Heat
//!
//! Leaves that evaporate water take heat from the air, a sink of the energy equation spread
//! evenly over the zone, W/m³ (Gromke et al. 2015, Build. Environ. 83, 11–26). The water vapour
//! is not followed.

use crate::field::ScalarField;
use crate::sources::{MomentumSource, SourceContext};
use crate::{FvMesh, V3};
use fluidcraft_case::setup::ZoneShape;
use fluidcraft_case::vegetation::{CanopyConstants, Vegetation};
use fluidcraft_case::zones::PhysicsZone;
use std::sync::Arc;

/// The plants in some cells, as the turbulence models take them: C_d a of each cell and the
/// constants of their terms.
#[derive(Clone, Debug, PartialEq)]
pub struct Canopy {
    pub cells: Vec<usize>,
    /// C_d a of each of `cells`, 1/m.
    pub cd_a: Vec<f64>,
    pub constants: CanopyConstants,
}

/// k below this share of |u|² counts as this much where it divides: air without turbulence that
/// enters a crown (a turbulence intensity of 0.1 %).
const LEAST_K: f64 = 1e-6;

impl Canopy {
    /// Whether the plants do more than hold the flow back.
    pub fn makes_turbulence(&self) -> bool {
        self.constants.beta_p > 0.0 || self.constants.beta_d > 0.0
    }

    /// (cell, C_d a, |u|) of every cell.
    fn each<'a>(&'a self, u: &'a [ScalarField; 3]) -> impl Iterator<Item = (usize, f64, f64)> + 'a {
        self.cells.iter().zip(&self.cd_a).map(move |(&c, &r)| (c, r, speed(u, c)))
    }

    /// Add S_k to the k equation: explicit part `su` (m²/s³), implicit coefficient `sp` (1/s).
    pub fn add_k(&self, u: &[ScalarField; 3], su: &mut [f64], sp: &mut [f64]) {
        let k = &self.constants;
        for (c, r, s) in self.each(u) {
            su[c] += r * k.beta_p * s * s * s;
            sp[c] += r * k.beta_d * s;
        }
    }

    /// Add S_ε to the ε equation, `k` and `epsilon` as they stand.
    pub fn add_epsilon(&self, u: &[ScalarField; 3], k: &[f64], epsilon: &[f64], su: &mut [f64], sp: &mut [f64]) {
        let q = &self.constants;
        for (c, r, s) in self.each(u) {
            su[c] += r * q.c_e4 * q.beta_p * s * s * s * epsilon[c] / k[c].max(LEAST_K * s * s).max(1e-30);
            sp[c] += r * q.c_e5 * q.beta_d * s;
        }
    }

    /// Add S_ω to the ω equation, `k` and `omega` as they stand.
    pub fn add_omega(&self, u: &[ScalarField; 3], k: &[f64], omega: &[f64], su: &mut [f64], sp: &mut [f64]) {
        let q = &self.constants;
        for (c, r, s) in self.each(u) {
            let rate = r * ((q.c_e4 - 1.0) * q.beta_p * s * s * s / k[c].max(LEAST_K * s * s).max(1e-30) - (q.c_e5 - 1.0) * q.beta_d * s);
            if rate > 0.0 {
                su[c] += rate * omega[c];
            } else {
                sp[c] -= rate;
            }
        }
    }
}

fn speed(u: &[ScalarField; 3], c: usize) -> f64 {
    let v = [u[0].cells[c], u[1].cells[c], u[2].cells[c]];
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// The cells that `shape` covers, each with the share of its volume inside the shape and the
/// mean of `value` over the whole cell, `value` counting as zero outside the shape.
///
/// A cell with all its corners inside (the shapes are convex) takes the value at its centre. The
/// cells across the shape's surface are cut into the tetrahedra between their centre, the centre
/// of a face and an edge of it, each tetrahedron into eight of equal volume, and the value is
/// taken at the centres of those: 192 points in a hexahedron.
pub fn share_out(m: &FvMesh, shape: &ZoneShape, value: impl Fn(V3) -> f64) -> Vec<(usize, f64, f64)> {
    let (mesh, (lo, hi)) = (&m.mesh, shape.bounds());
    let (points, fc) = (mesh.points(), mesh.face_centres());
    let mut out = vec![];
    for (c, &centre) in mesh.cell_centres().iter().enumerate() {
        let (mut a, mut b, mut inside) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3], true);
        for p in mesh.cell_face_points(c).map(|p| points[p]) {
            for k in 0..3 {
                a[k] = a[k].min(p[k]);
                b[k] = b[k].max(p[k]);
            }
            inside &= shape.contains(p);
        }
        if (0..3).any(|k| a[k] > hi[k] || b[k] < lo[k]) {
            continue;
        }
        if inside {
            out.push((c, 1.0, value(centre)));
            continue;
        }
        let (mut whole, mut share, mut sum) = (0.0, 0.0, 0.0);
        for &f in mesh.cell_faces(c) {
            let corners = mesh.face(f);
            for (i, &p) in corners.iter().enumerate() {
                let tet = [centre, fc[f], points[p], points[corners[(i + 1) % corners.len()]]];
                let volume = tet_volume(&tet);
                whole += volume;
                for w in &EIGHTHS {
                    let x: V3 = [0, 1, 2].map(|k| (0..4).map(|v| w[v] * tet[v][k]).sum());
                    if shape.contains(x) {
                        share += 0.125 * volume;
                        sum += 0.125 * volume * value(x);
                    }
                }
            }
        }
        if share > 0.0 {
            out.push((c, share / whole, sum / whole));
        }
    }
    out
}

/// The centres of the eight tetrahedra of equal volume that the midpoints of its edges cut a
/// tetrahedron into (four at the corners, four in the octahedron between them), as weights of
/// its corners.
const EIGHTHS: [[f64; 4]; 8] = [
    [0.625, 0.125, 0.125, 0.125],
    [0.125, 0.625, 0.125, 0.125],
    [0.125, 0.125, 0.625, 0.125],
    [0.125, 0.125, 0.125, 0.625],
    [0.375, 0.25, 0.125, 0.25],
    [0.25, 0.125, 0.25, 0.375],
    [0.125, 0.25, 0.375, 0.25],
    [0.25, 0.375, 0.25, 0.125],
];

fn tet_volume(t: &[V3; 4]) -> f64 {
    let [a, b, c] = [1, 2, 3].map(|i| [0, 1, 2].map(|k| t[i][k] - t[0][k]));
    (a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])).abs() / 6.0
}

/// The drag of a vegetation zone's plants on the flow.
pub struct Leaves {
    name: String,
    canopy: Arc<Canopy>,
    /// The share of each of the canopy's cells that the zone covers.
    share: Vec<f64>,
    /// Heat the leaves take from the fluid, W per m³ of the zone (0: none).
    cooling: f64,
    notes: Vec<String>,
}

impl Leaves {
    /// The plants of zone `z` (model `v`) in the cells of `m` it covers, growing along `up`.
    /// Fails when the zone covers none.
    pub fn from_zone(z: &PhysicsZone, v: &Vegetation, m: &FvMesh, up: V3) -> Result<Leaves, String> {
        if let Some(p) = z.problem() {
            return Err(p);
        }
        let cells = share_out(m, &z.shape, v.resistance_in(&z.shape, up));
        if cells.is_empty() {
            return Err(format!("the plants of zone {} stand outside the mesh", z.name));
        }
        let constants = v.turbulence.constants().unwrap_or(CanopyConstants { beta_p: 0.0, beta_d: 0.0, c_e4: 0.0, c_e5: 0.0 });
        let canopy = Canopy { cells: cells.iter().map(|c| c.0).collect(), cd_a: cells.iter().map(|c| c.2).collect(), constants };
        Ok(Leaves { name: z.name.clone(), canopy: Arc::new(canopy), share: cells.iter().map(|c| c.1).collect(), cooling: v.cooling, notes: vec![] })
    }

    /// The plants for the turbulence model.
    pub fn canopy(&self) -> Arc<Canopy> {
        self.canopy.clone()
    }

    /// Leave the heat out of the report: no equation takes it.
    pub fn without_heat(mut self) -> Leaves {
        self.cooling = 0.0;
        self
    }

    /// Take the heat the plants draw from the air out of the energy equation's `source` (K/s in
    /// every cell), for a fluid of `rho_cp` J/(m³·K).
    pub fn cool(&self, rho_cp: f64, source: &mut [f64]) {
        for (&c, s) in self.canopy.cells.iter().zip(&self.share) {
            source[c] -= s * self.cooling / rho_cp;
        }
    }

    /// Whether the plants take heat from the air.
    pub fn cools(&self) -> bool {
        self.cooling > 0.0
    }

    /// Say `text` about the zone in the run's output.
    pub fn note(&mut self, text: &str) {
        self.notes.push(format!("vegetation \"{}\": {text}", self.name));
    }
}

impl MomentumSource for Leaves {
    fn name(&self) -> &str {
        &self.name
    }

    fn resists(&self) -> bool {
        true
    }

    fn add(&self, ctx: &SourceContext, _i: usize, _su: &mut [f64], sp: &mut [f64]) {
        for (c, r, s) in self.canopy.each(ctx.u) {
            sp[c] += r * s;
        }
    }

    /// The force of the wind on the plants (m⁴/s² per unit density), the mean wind speed among
    /// them (m/s) and the heat they take from the air (W).
    fn report(&self, ctx: &SourceContext) -> Vec<(String, f64, &'static str)> {
        let vol = ctx.mesh.mesh.cell_volumes();
        let (mut force, mut mean, mut volume) = ([0.0; 3], 0.0, 0.0);
        for ((c, r, s), share) in self.canopy.each(ctx.u).zip(&self.share) {
            for (f, u) in force.iter_mut().zip(ctx.u) {
                *f += vol[c] * r * s * u.cells[c];
            }
            mean += share * vol[c] * s;
            volume += share * vol[c];
        }
        let mut v = vec![
            ("force x".into(), force[0], "m⁴/s²"),
            ("force y".into(), force[1], "m⁴/s²"),
            ("force z".into(), force[2], "m⁴/s²"),
            ("mean speed among the leaves".into(), if volume > 0.0 { mean / volume } else { 0.0 }, "m/s"),
        ];
        if self.cooling > 0.0 {
            v.push(("heat taken from the air".into(), self.cooling * volume, "W"));
        }
        v
    }

    fn warnings(&self) -> Vec<String> {
        self.notes.clone()
    }
}

/// Give turbulence model `t` the plants `canopies` that act on turbulence. Where it takes only
/// their drag, says why, for the run's output.
pub fn join_turbulence(t: Option<&mut crate::turbulence::Turbulence>, canopies: Vec<Arc<Canopy>>) -> Option<String> {
    let t = t?;
    let canopies: Vec<_> = canopies.into_iter().filter(|c| c.makes_turbulence()).collect();
    if canopies.is_empty() || t.model.set_canopies(canopies) {
        return None;
    }
    let model = t.model.model();
    let why = if model.scale_resolving() { "makes the eddies behind the leaves itself" } else { "has no terms for the turbulence that plants make" };
    Some(format!("the turbulence model {} {why}, so only the plants' drag acts", model.label()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Bc;
    use fluidcraft_mesh::block::BlockMesh;

    #[test]
    fn still_air_and_air_without_turbulence_give_finite_terms() {
        let m = FvMesh::new(BlockMesh::new_2d(3, 1, [0.0, 0.0], [3.0, 1.0], 1.0).build().unwrap());
        // at rest, blowing without turbulence, blowing with some
        let mut u = [0, 1, 2].map(|_| ScalarField::uniform(&m, "U", 0.0, Bc::ZeroGradient));
        u[0].cells = vec![0.0, 3.0, 3.0];
        let k = [0.0, 0.0, 1.0];
        let canopy = Canopy { cells: vec![0, 1, 2], cd_a: vec![0.2; 3], constants: CanopyConstants { beta_p: 1.0, beta_d: 5.1, c_e4: 0.9, c_e5: 0.9 } };
        let (mut su, mut sp) = ([vec![0.0; 3], vec![0.0; 3], vec![0.0; 3]], [vec![0.0; 3], vec![0.0; 3], vec![0.0; 3]]);
        canopy.add_k(&u, &mut su[0], &mut sp[0]);
        canopy.add_epsilon(&u, &k, &[1e-3; 3], &mut su[1], &mut sp[1]);
        canopy.add_omega(&u, &k, &[2.0; 3], &mut su[2], &mut sp[2]);
        for (what, v) in [("explicit", &su), ("implicit", &sp)] {
            assert!(v.iter().flatten().all(|x| x.is_finite() && *x >= 0.0), "{what}: {v:?}");
            assert!(v.iter().all(|q| q[0] == 0.0), "still air among the plants: {v:?}");
        }
        // by hand at k = 1 m²/s², ε = 10⁻³ m²/s³ and ω = 2 1/s
        assert!((su[0][2] - 0.2 * 27.0).abs() < 1e-12 && (sp[0][2] - 0.2 * 5.1 * 3.0).abs() < 1e-12);
        assert!((su[1][2] - 0.2 * 0.9 * 27.0 * 1e-3).abs() < 1e-15 && (sp[1][2] - 0.2 * 0.9 * 5.1 * 3.0).abs() < 1e-12);
        // C_ε4 = C_ε5 = 0.9: (−0.1 · 27 + 0.1 · 5.1 · 3) · 0.2 < 0, so ω only falls
        assert!(su[2][2] == 0.0 && (sp[2][2] - 0.2 * (2.7 - 1.53)).abs() < 1e-12, "{su:?} {sp:?}");
    }
}
