// SPDX-License-Identifier: AGPL-3.0-or-later
//! Curvature correction of k-ω SST and Spalart–Allmaras ("rotation/curvature correction"):
//! the production of turbulence is multiplied by a factor that feels the rotation and the
//! curvature of the streamlines (Spalart & Shur 1997), in the form of Shur et al. (2000) for
//! Spalart–Allmaras (SA-RC) and of Smirnov & Menter (2009) for SST (SST-CC):
//!
//! ```text
//! f_rotation = (1 + c_r1) 2r*/(1 + r*) [1 − c_r3 atan(c_r2 r̃)] − c_r1,
//! f_r1       = max(0, min(1.25, f_rotation)),
//! r*         = S / W,
//! r̃         = 2 W_ik S_jk [DS_ij/Dt + (ε_imn S_jn + ε_jmn S_in) Ω_m] / D⁴,     D² = ½ (S² + W²)    (SA),
//! r̃         = 2 W_ik S_jk [DS_ij/Dt + (ε_imn S_jn + ε_jmn S_in) Ω_m] / (W D³), D² = max(S², 0.09 ω²) (SST),
//! ```
//!
//! with S_ij = ½(∂u_i/∂x_j + ∂u_j/∂x_i), W_ij = ½(∂u_i/∂x_j − ∂u_j/∂x_i) + ε_mji Ω_m (the
//! vorticity seen from a frame turning at Ω, plus the frame's own rotation), S² = 2 S_ij S_ij,
//! W² = 2 W_ij W_ij, and c_r1 = 1, c_r3 = 1, c_r2 = 12 for SA and 2 for SST. In SST it multiplies
//! the production of both k and ω (Smirnov & Menter 2009), in SA the production c_b1 S̃ ν̃.
//!
//! In a plane shear flow r* = 1 and r̃ = 0, so f_r1 = 1 and the model is as calibrated. Rotation
//! and curvature tilt the balance: r* = S/W falls below 1 where the vorticity, frame rotation
//! included, outweighs the strain, and r̃, the rate at which the principal axes of the strain
//! turn relative to the vorticity, measures the curvature of the streamlines. The factor falls
//! to 0 where they stabilise the flow (the convex wall of a bend, the suction side of a rotating
//! passage, a vortex core) and rises to 1.25 where they destabilise it (a concave wall, the
//! pressure side).
//!
//! # How FluidCraft evaluates it
//!
//! * **Frames.** FluidCraft solves for the absolute velocity, also in a frozen-rotor zone
//!   ([`crate::mrf`]). The gradient of the rigid rotation Ω × r is antisymmetric, with the
//!   components −ε_ijk Ω_k, so the antisymmetric part of the absolute velocity gradient is
//!   exactly the W above (the frame's vorticity plus its rotation) and its symmetric part the
//!   frame's S: both come straight from ∇u, in every frame. The term in Ω is
//!   [Ω̂, S] = Ω̂ S − S Ω̂, with Ω̂ the cross-product matrix of the frame's Ω (Ω̂ v = Ω × v); it is
//!   added in the cells of each zone. Together with the rate of change of S seen from the frame
//!   it is the rate of change following the fluid seen from a frame at rest, so the factor does
//!   not depend on the frame a region is solved in.
//! * **DS/Dt.** Its convective part is carried by the flux the turbulence equations use,
//!   relative to the frame in a zone and to the mesh where the mesh moves:
//!   (1/V) Σ_f F_f (S_f − S_P) over the faces of a cell, F_f the outward flux and S_f linearly
//!   interpolated (S_f = S_P on boundary faces), which is u·∇S for a divergence-free flux. A
//!   transient run adds ∂S/∂t = (S − S_old)/Δt, with S_old that of the last update of the
//!   previous time step (first order whatever the time scheme: the factor is evaluated
//!   explicitly, as a source). A steady run, and the first step of a transient one, take the
//!   convective part alone, which is exact for a flow that is steady in its frame.
//! * **Limits.** Shur et al. (2000) leave SA's f_r1 unlimited, so its production can turn
//!   negative; FluidCraft applies Smirnov & Menter's limits 0 and 1.25 to both models, so the
//!   production stays non-negative (as the linearised sources of the models assume) and the
//!   eddy viscosity is not over-produced.
//! * **Strength.** The case's C_scale scales the departure from 1 of the unlimited function:
//!   f = max(0, min(1.25, 1 + C_scale (f_rotation − 1))). C_scale = 1 is the published
//!   correction; Fluent's *Curvature Correction Coefficient* has the same default and role.
//! * **Degenerate points.** Without any velocity gradient the factor is 1. 2r*/(1 + r*) is
//!   evaluated as 2S/(S + W), finite where W = 0; there SST's r̃ is 0 (its numerator vanishes
//!   with W too).
//! * **Nearly irrotational flow.** Where the vorticity is small beside the strain (a free
//!   vortex, the core of a Taylor–Couette flow whose angular momentum is nearly constant) r* is
//!   large, so the factor sits at one of its limits. SA's r̃, over D⁴, goes to 0 with W and
//!   leaves the factor at 1.25. SST's r̃, over W D³, keeps its size and takes the sign of the
//!   small vorticity, so there the factor can jump between 0 and 1.25 from cell to cell with
//!   that sign. That is the published form, and it is left as it is.
//!
//! The factor of every cell is a field of the run ("Curvature correction factor").
//!
//! Sources:
//! * P. R. Spalart, M. L. Shur (1997), "On the sensitization of turbulence models to rotation
//!   and curvature", *Aerospace Science and Technology* 1(5), 297–302.
//! * M. L. Shur, M. K. Strelets, A. K. Travin, P. R. Spalart (2000), "Turbulence modeling in
//!   rotating and curved channels: assessing the Spalart–Shur correction", *AIAA Journal*
//!   38(5), 784–792.
//! * P. E. Smirnov, F. R. Menter (2009), "Sensitization of the SST turbulence model to rotation
//!   and curvature by applying the Spalart–Shur correction term", *ASME Journal of
//!   Turbomachinery* 131(4), 041010.

use super::{Model, BETA_STAR};
use crate::ops::TimeScheme;
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use rayon::prelude::*;

/// The largest factor (Smirnov & Menter 2009).
pub const F_MAX: f64 = 1.25;

/// A 3 × 3 tensor, `t[i][j]`.
pub type M3 = [[f64; 3]; 3];

/// The constants of the correction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Constants {
    pub c_r1: f64,
    pub c_r2: f64,
    pub c_r3: f64,
}

/// Which model's form of the correction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Form {
    /// SA-RC (Shur et al. 2000): r̃ over D⁴ with D² = ½(S² + W²), c_r2 = 12.
    SpalartAllmaras,
    /// SST-CC (Smirnov & Menter 2009): r̃ over W D³ with D² = max(S², 0.09 ω²), c_r2 = 2.
    Sst,
}

impl Form {
    /// The form for RANS model `model`: SST (also with the γ transition model and under a DES)
    /// or Spalart–Allmaras (also under a DES); None for the models without one.
    pub fn of(model: Model) -> Option<Form> {
        match model {
            Model::KOmegaSst
            | Model::KOmegaSstGamma
            | Model::KOmegaSstGammaReTheta
            | Model::SstDes(_) => Some(Form::Sst),
            Model::SpalartAllmaras | Model::SaDes(_) => Some(Form::SpalartAllmaras),
            _ => None,
        }
    }

    pub fn constants(self) -> Constants {
        match self {
            Form::SpalartAllmaras => Constants {
                c_r1: 1.0,
                c_r2: 12.0,
                c_r3: 1.0,
            },
            Form::Sst => Constants {
                c_r1: 1.0,
                c_r2: 2.0,
                c_r3: 1.0,
            },
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Form::SpalartAllmaras => "SA-RC (Shur et al. 2000)",
            Form::Sst => "SST-CC (Smirnov & Menter 2009)",
        }
    }
}

/// The strain rate S_ij and the vorticity tensor W_ij of the velocity gradient
/// `g[i][j] = ∂u_i/∂x_j`.
pub fn split(g: &M3) -> (M3, M3) {
    let mut s = [[0.0; 3]; 3];
    let mut w = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            s[i][j] = 0.5 * (g[i][j] + g[j][i]);
            w[i][j] = 0.5 * (g[i][j] - g[j][i]);
        }
    }
    (s, w)
}

/// The frame's term (ε_imn S_jn + ε_jmn S_in) Ω_m = [Ω̂, S] = Ω̂ S − S Ω̂, with Ω̂ the
/// cross-product matrix of the angular velocity `omega` (Ω̂ v = Ω × v).
pub fn frame_term(omega: V3, s: &M3) -> M3 {
    let [a, b, c] = omega;
    let o = [[0.0, -c, b], [c, 0.0, -a], [-b, a, 0.0]];
    let mut t = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                t[i][j] += o[i][k] * s[k][j] - s[i][k] * o[k][j];
            }
        }
    }
    t
}

/// The unlimited f_rotation from the strain rate S, the vorticity W (both magnitudes, 1/s) and
/// r̃.
pub fn f_rotation(c: Constants, strain: f64, vorticity: f64, r_tilde: f64) -> f64 {
    // 2 r*/(1 + r*) with r* = S/W, as 2S/(S + W): finite where W = 0
    let ratio = 2.0 * strain / (strain + vorticity);
    (1.0 + c.c_r1) * ratio * (1.0 - c.c_r3 * (c.c_r2 * r_tilde).atan()) - c.c_r1
}

/// The factor on the production at one point: strain rate `s`, vorticity tensor `w` (with the
/// frame's rotation), `dsdt` the rate of change of S following the fluid (with the frame's
/// term), `omega` the specific dissipation rate of SST (1/s; unused by SA) and `scale` the
/// strength C_scale.
pub fn factor(form: Form, s: &M3, w: &M3, dsdt: &M3, omega: f64, scale: f64) -> f64 {
    let (mut s2, mut w2, mut num) = (0.0, 0.0, 0.0);
    for i in 0..3 {
        for j in 0..3 {
            s2 += 2.0 * s[i][j] * s[i][j];
            w2 += 2.0 * w[i][j] * w[i][j];
            let ws: f64 = (0..3).map(|k| w[i][k] * s[j][k]).sum();
            num += 2.0 * ws * dsdt[i][j];
        }
    }
    let (sm, wm) = (s2.sqrt(), w2.sqrt());
    let magnitude = sm + wm;
    if magnitude.is_nan() || magnitude <= 0.0 {
        return 1.0;
    }
    let den = match form {
        Form::SpalartAllmaras => {
            let d2 = 0.5 * (s2 + w2);
            d2 * d2
        }
        Form::Sst => {
            let d2 = s2.max(BETA_STAR * omega * omega);
            wm * d2 * d2.sqrt()
        }
    };
    let r_tilde = if den > 0.0 && den.is_finite() {
        num / den
    } else {
        0.0
    };
    let f = 1.0 + scale * (f_rotation(form.constants(), sm, wm, r_tilde) - 1.0);
    if f.is_nan() {
        1.0
    } else {
        f.clamp(0.0, F_MAX)
    }
}

/// S as [xx, yy, zz, xy, yz, zx].
type Sym = [f64; 6];

fn sym(s: &M3) -> Sym {
    [s[0][0], s[1][1], s[2][2], s[0][1], s[1][2], s[2][0]]
}

fn full(v: &Sym) -> M3 {
    [[v[0], v[3], v[5]], [v[3], v[1], v[4]], [v[5], v[4], v[2]]]
}

/// The correction of a run: the form of its model, the strength, the rotation of the frames
/// and the strain rate of the last update.
#[derive(Clone, Debug)]
pub struct Curvature {
    pub form: Form,
    /// The strength C_scale (1: as published).
    pub scale: f64,
    /// Angular velocity of the frame each cell is solved in, rad/s (empty: every cell at rest).
    frame: Vec<V3>,
    /// S of every cell at the last update.
    strain: Vec<Sym>,
    /// S at the end of the previous time step (transient runs).
    old: Option<Vec<Sym>>,
    /// The factor on the production of every cell (1 until the first update).
    pub factor: Vec<f64>,
}

impl Curvature {
    /// The correction of RANS model `model` on `n` cells with the strength `scale`; None for a
    /// model without one.
    pub fn new(model: Model, n: usize, scale: f64) -> Option<Curvature> {
        Some(Curvature {
            form: Form::of(model)?,
            scale,
            frame: Vec::new(),
            strain: Vec::new(),
            old: None,
            factor: vec![1.0; n],
        })
    }

    /// Solve `cells` in a frame turning at the angular velocity `omega` (rad/s, a frozen-rotor
    /// zone's).
    pub fn add_frame(&mut self, omega: V3, cells: &[usize]) {
        if self.frame.len() != self.factor.len() {
            self.frame = vec![[0.0; 3]; self.factor.len()];
        }
        for &c in cells {
            if let Some(f) = self.frame.get_mut(c) {
                *f = omega;
            }
        }
    }

    /// Start a time step: the strain rate of the last update becomes the old one.
    pub fn store_old(&mut self) {
        if !self.strain.is_empty() {
            self.old = Some(self.strain.clone());
        }
    }

    /// Forget the old strain rate (the time step changed or the run starts again).
    pub fn drop_old(&mut self) {
        self.old = None;
    }

    /// Write the strain rates and the factor for a restart file: a step takes the rate of change of the strain from
    /// the step before.
    pub fn save(&self, w: &mut Writer) {
        w.f64s("curvature.factor", &self.factor);
        for (name, v) in [("strain", Some(&self.strain)), ("old", self.old.as_ref())] {
            if let Some(v) = v {
                w.f64s(&format!("curvature.{name}"), v.as_flattened());
            }
        }
    }

    /// Read what [`Curvature::save`] wrote (a file without it: the next step takes no rate of change).
    pub fn load(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        if !r.has("curvature.strain") {
            return Ok(());
        }
        r.f64s_into("curvature.factor", &mut self.factor)?;
        self.strain = r.f64s("curvature.strain")?.as_chunks::<6>().0.to_vec();
        self.old = if r.has("curvature.old") { Some(r.f64s("curvature.old")?.as_chunks::<6>().0.to_vec()) } else { None };
        Ok(())
    }

    /// Bring the factor up to date with the flow: `flux` the face fluxes that carry the
    /// turbulence (relative to frames and to the moving mesh), `grad_u[i][c]` = ∇u_i of the
    /// absolute velocity, `time` the step of a transient run, `omega` SST's ω in the cells
    /// (unused by SA).
    pub fn update(
        &mut self,
        m: &FvMesh,
        flux: &[f64],
        grad_u: &[Vec<V3>],
        time: Option<(f64, TimeScheme)>,
        omega: Option<&[f64]>,
    ) {
        let n = m.n_cells();
        if self.factor.len() != n {
            // another mesh: start afresh (frames do not carry over)
            *self = Curvature {
                factor: vec![1.0; n],
                frame: Vec::new(),
                strain: Vec::new(),
                old: None,
                ..*self
            };
        }
        let gradient = |c: usize| -> M3 { [grad_u[0][c], grad_u[1][c], grad_u[2][c]] };
        let strain: Vec<Sym> = (0..n)
            .into_par_iter()
            .map(|c| sym(&split(&gradient(c)).0))
            .collect();
        // the convective rate of change, (1/V) Σ_f F_f (S_f − S_P)
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let mut rate = vec![[0.0; 6]; n];
        for f in 0..m.n_internal() {
            let (p, q, w, fl) = (own[f], nb[f], m.weight[f], flux[f]);
            // each cell takes the other's tensor in its own frame, which is another one across a rotational period
            let (sp, sq) = match m.rotation(f) {
                None => (strain[p], strain[q]),
                Some(_) => (sym(&m.tensor_from_owner(f, full(&strain[p]))), sym(&m.tensor_from_neighbour(f, full(&strain[q])))),
            };
            for k in 0..6 {
                rate[p][k] += fl * (w * strain[p][k] + (1.0 - w) * sq[k] - strain[p][k]);
                rate[q][k] -= fl * (w * sp[k] + (1.0 - w) * strain[q][k] - strain[q][k]);
            }
        }
        let vol = m.mesh.cell_volumes();
        let old = self.old.as_ref().filter(|o| o.len() == n);
        let dt = time.map(|(dt, _)| dt).filter(|dt| *dt > 0.0);
        let frame = (self.frame.len() == n).then_some(&self.frame[..]);
        let (form, scale) = (self.form, self.scale);
        self.factor = (0..n)
            .into_par_iter()
            .map(|c| {
                let (s, w) = split(&gradient(c));
                let mut d = rate[c].map(|r| r / vol[c]);
                if let (Some(old), Some(dt)) = (old, dt) {
                    for k in 0..6 {
                        d[k] += (strain[c][k] - old[c][k]) / dt;
                    }
                }
                let mut d = full(&d);
                if let Some(o) = frame.map(|f| f[c]).filter(|o| *o != [0.0; 3]) {
                    let t = frame_term(o, &s);
                    for i in 0..3 {
                        for j in 0..3 {
                            d[i][j] += t[i][j];
                        }
                    }
                }
                factor(form, &s, &w, &d, omega.map_or(0.0, |o| o[c]), scale)
            })
            .collect();
        self.strain = strain;
    }

    /// The factor over the cells, as a line for the run's summary.
    pub fn summary(&self) -> String {
        let f = &self.factor;
        let n = f.len().max(1) as f64;
        let (lo, hi) = f
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
                (a.min(*v), b.max(*v))
            });
        let mean = f.iter().sum::<f64>() / n;
        let share =
            |keep: &dyn Fn(f64) -> bool| 100.0 * f.iter().filter(|v| keep(**v)).count() as f64 / n;
        format!(
            "curvature correction {}: production × {lo:.2} to × {hi:.2}, × {mean:.2} on average; damped by more than 10 % in {:.0} % of the cells, raised by more than 10 % in {:.0} %",
            self.form.label(),
            share(&|v| v < 0.9),
            share(&|v| v > 1.1)
        )
    }
}

/// Switch the correction on for the RANS model of `flow` with the case's settings `settings`,
/// solving the cells of the frozen-rotor zones `frames` in their frames. Nothing happens
/// without settings or without a model that takes it (the case check says so).
pub fn attach(
    flow: &mut crate::simple::Simple,
    settings: Option<&fluidcraft_case::curvature::CurvatureCorrection>,
    frames: &[crate::mrf::Frame],
) {
    let n = flow.m.n_cells();
    if let Some(t) = flow.turbulence.as_mut() {
        switch_on(t, n, settings, frames.iter().map(|f| (f.spin.vector(), &f.cells[..])));
    }
}

/// Switch the case's correction on in the turbulence model `t` of a run on `n` cells: nothing without `settings`, or for a model that has no
/// such correction. `frames` are the angular velocities (rad/s) of the rotating frames and the cells solved in each.
pub fn switch_on<'a>(t: &mut super::Turbulence, n: usize, settings: Option<&fluidcraft_case::curvature::CurvatureCorrection>, frames: impl Iterator<Item = (V3, &'a [usize])>) {
    let Some(mut c) = settings.and_then(|cc| Curvature::new(t.model.model(), n, cc.scale())) else {
        return;
    };
    for (omega, cells) in frames {
        c.add_frame(omega, cells);
    }
    t.curvature = Some(c);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The gradient of the absolute velocity of the homogeneous shear u = σ y e_x seen from a
    /// frame turning at Ω about z: ∇(w + Ω × r).
    fn rotating_shear(sigma: f64, rot: f64) -> M3 {
        [[0.0, sigma - rot, 0.0], [rot, 0.0, 0.0], [0.0, 0.0, 0.0]]
    }

    /// The factor of the rotating homogeneous shear, steady in its frame (DS/Dt = 0 there).
    fn of_rotating_shear(form: Form, sigma: f64, rot: f64, omega: f64, scale: f64) -> f64 {
        let (s, w) = split(&rotating_shear(sigma, rot));
        factor(form, &s, &w, &frame_term([0.0, 0.0, rot], &s), omega, scale)
    }

    /// The same by hand: S = |σ|, W = |σ − 2Ω|, and 2 W_ik S_jk [Ω̂, S]_ij = −σ² Ω (σ − 2Ω).
    fn by_hand(form: Form, sigma: f64, rot: f64, omega: f64) -> f64 {
        let (s, w) = (sigma.abs(), (sigma - 2.0 * rot).abs());
        let num = -sigma * sigma * rot * (sigma - 2.0 * rot);
        let rt = match form {
            Form::SpalartAllmaras => num / (0.5 * (s * s + w * w)).powi(2),
            Form::Sst => num / (w * (s * s).max(0.09 * omega * omega).powf(1.5)),
        };
        f_rotation(form.constants(), s, w, rt).clamp(0.0, F_MAX)
    }

    #[test]
    fn a_plane_shear_flow_keeps_its_production() {
        for form in [Form::SpalartAllmaras, Form::Sst] {
            for sigma in [-3.0, 0.5, 40.0] {
                let f = of_rotating_shear(form, sigma, 0.0, 1.0, 1.0);
                assert!((f - 1.0).abs() < 1e-14, "{form:?} σ {sigma}: {f}");
            }
        }
    }

    #[test]
    fn rotation_against_the_shear_damps_it_and_with_it_stirs_it_up() {
        // Bradshaw's criterion: unstable for 0 < 2Ω/σ < 1, stable for Ω/σ < 0
        let sigma = 1.0;
        for form in [Form::SpalartAllmaras, Form::Sst] {
            for rot in [-0.5, -0.1, -0.01, -0.002, 0.002, 0.01, 0.1] {
                let f = of_rotating_shear(form, sigma, rot, 0.1, 1.0);
                let want = by_hand(form, sigma, rot, 0.1);
                assert!(
                    (f - want).abs() < 1e-12,
                    "{form:?} Ω {rot}: {f} against {want}"
                );
                if rot < 0.0 {
                    assert!(f < 1.0, "{form:?} Ω {rot}: {f}");
                } else {
                    assert!(f > 1.0, "{form:?} Ω {rot}: {f}");
                }
            }
            // strong stabilising rotation shuts the production off; weak destabilising rotation
            // raises it without reaching the limit (SA's c_r2 = 12 makes it the more sensitive)
            assert_eq!(of_rotating_shear(form, sigma, -0.5, 0.1, 1.0), 0.0);
            let weak = of_rotating_shear(form, sigma, 0.002, 0.1, 1.0);
            assert!(weak > 1.0 && weak < F_MAX, "{form:?}: {weak}");
            // the same flow turned the other way round is the same flow
            assert!(
                (of_rotating_shear(form, -sigma, -0.1, 0.1, 1.0)
                    - of_rotating_shear(form, sigma, 0.1, 0.1, 1.0))
                .abs()
                    < 1e-12
            );
        }
        // SST's D² takes β* ω² where ω outweighs the strain: a weaker correction
        let (calm, busy) = (
            of_rotating_shear(Form::Sst, sigma, -0.01, 0.1, 1.0),
            of_rotating_shear(Form::Sst, sigma, -0.01, 30.0, 1.0),
        );
        assert!(calm < busy && busy < 1.0, "{calm} {busy}");
    }

    #[test]
    fn the_strength_scales_the_departure_from_one() {
        let (s, w) = split(&rotating_shear(1.0, -0.01));
        let d = frame_term([0.0, 0.0, -0.01], &s);
        let full = factor(Form::Sst, &s, &w, &d, 0.1, 1.0);
        let half = factor(Form::Sst, &s, &w, &d, 0.1, 0.5);
        assert!(
            (half - (1.0 + 0.5 * (full - 1.0))).abs() < 1e-14,
            "{full} {half}"
        );
        assert!(half > full && half < 1.0);
    }

    #[test]
    fn no_gradient_no_correction_and_no_nan() {
        let z = [[0.0; 3]; 3];
        for form in [Form::SpalartAllmaras, Form::Sst] {
            assert_eq!(factor(form, &z, &z, &z, 1.0, 1.0), 1.0);
            // a pure strain: r* has no bound, the factor its upper limit
            let (s, w) = split(&[[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 0.0]]);
            let f = factor(form, &s, &w, &z, 0.0, 1.0);
            assert_eq!(f, F_MAX, "{form:?}");
            // pure rotation: no strain, no production to keep
            let (s, w) = split(&rotating_shear(0.0, 1.0));
            assert_eq!(
                factor(form, &s, &w, &frame_term([0.0, 0.0, 1.0], &s), 0.0, 1.0),
                0.0
            );
        }
        assert_eq!(Form::of(Model::KOmega), None);
        assert_eq!(
            Form::of(Model::SaDes(super::super::des::Variant::Ddes)),
            Some(Form::SpalartAllmaras)
        );
        assert_eq!(Form::of(Model::KOmegaSstGamma), Some(Form::Sst));
    }

    #[test]
    fn the_frame_term_is_the_turning_of_the_components() {
        // S turned by a small angle θ about an axis a changes by θ [â, S]
        let (s, _) = split(&[[0.3, 1.2, -0.4], [0.1, -0.7, 0.9], [0.5, 0.2, 0.4]]);
        let a = [0.36, -0.48, 0.8];
        let th = 1e-6;
        // rotation matrix R = I + θ â + O(θ²)
        let t = frame_term(a, &s);
        let ah = [[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]];
        let r: M3 = std::array::from_fn(|i| {
            std::array::from_fn(|j| f64::from(u8::from(i == j)) + th * ah[i][j])
        });
        for i in 0..3 {
            for j in 0..3 {
                let turned: f64 = (0..3)
                    .flat_map(|k| (0..3).map(move |l| (k, l)))
                    .map(|(k, l)| r[i][k] * s[k][l] * r[j][l])
                    .sum();
                assert!(((turned - s[i][j]) / th - t[i][j]).abs() < 1e-5, "{i}{j}");
            }
        }
    }

    #[test]
    fn a_strain_that_turns_in_time_is_felt_like_a_frame_that_turns() {
        use fluidcraft_mesh::block::BlockMesh;
        // one steady cell whose velocity gradient turns at Ω about z: ∂S/∂t = [Ω̂, S], which a
        // transient run takes from the old time level
        let m = FvMesh::new(
            BlockMesh::new([1, 1, 1], [0.0; 3], [1.0; 3])
                .build()
                .unwrap(),
        );
        let flux = vec![0.0; m.mesh.n_faces()];
        let (rot, dt) = (0.3, 1e-4);
        let at = |t: f64| -> Vec<Vec<V3>> {
            let (c, s) = ((rot * t).cos(), (rot * t).sin());
            let r = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
            let g0 = [[0.2, 1.0, 0.0], [-0.3, -0.2, 0.0], [0.0, 0.0, 0.0]];
            // R g0 Rᵀ
            let g: M3 = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    (0..3)
                        .flat_map(|k| (0..3).map(move |l| (k, l)))
                        .map(|(k, l)| r[i][k] * g0[k][l] * r[j][l])
                        .sum()
                })
            });
            (0..3).map(|i| vec![g[i]]).collect()
        };
        let mut cc = Curvature::new(Model::SpalartAllmaras, 1, 0.01).unwrap();
        cc.update(&m, &flux, &at(0.0), Some((dt, TimeScheme::Euler)), None);
        // no old level yet: S does not change following the fluid
        let g = at(0.0);
        let (s, w) = split(&[g[0][0], g[1][0], g[2][0]]);
        assert!(
            (cc.factor[0] - factor(Form::SpalartAllmaras, &s, &w, &[[0.0; 3]; 3], 0.0, 0.01)).abs()
                < 1e-14
        );
        cc.store_old();
        cc.update(&m, &flux, &at(dt), Some((dt, TimeScheme::Euler)), None);
        let g = at(dt);
        let (s, w) = split(&[g[0][0], g[1][0], g[2][0]]);
        let want = factor(
            Form::SpalartAllmaras,
            &s,
            &w,
            &frame_term([0.0, 0.0, rot], &s),
            0.0,
            0.01,
        );
        let still = factor(Form::SpalartAllmaras, &s, &w, &[[0.0; 3]; 3], 0.0, 0.01);
        // the turning matters, and the old level accounts for it (first order in Δt)
        assert!((want - still).abs() > 1e-4, "{want} {still}");
        assert!(
            (cc.factor[0] - want).abs() < 1e-3 * (want - still).abs(),
            "{} against {want}",
            cc.factor[0]
        );
        // a steady run ignores the old level
        cc.update(&m, &flux, &at(dt), None, None);
        assert!((cc.factor[0] - still).abs() < 1e-14);
        cc.drop_old();
        assert!(cc.old.is_none());
    }
}
