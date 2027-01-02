// SPDX-License-Identifier: AGPL-3.0-or-later
//! Transported scalars: temperature (the energy equation of an incompressible flow), passive
//! scalars and dilute species, and the Boussinesq buoyancy they can drive.
//!
//! Every scalar φ obeys the same equation,
//!
//! ```text
//! ∂φ/∂t + ∇·(u φ) = ∇·((D + ν_t/Sc_t) ∇φ) + S
//! ```
//!
//! with a molecular diffusivity D (m²/s: the thermal diffusivity α = ν/Pr for temperature,
//! the mass diffusivity for a species) and, in a RANS run, the turbulent diffusivity ν_t/Sc_t
//! (Sc_t is the turbulent Prandtl number Pr_t for temperature, 0.85 by default; the turbulent
//! Schmidt number for a species, 0.7). Everything is kinematic, like the rest of the solver: a
//! heat flux enters as q/(ρ c_p) (K·m/s) and a heat source as q'''/(ρ c_p) (K/s).
//!
//! Next to walls where the mesh does not resolve the viscous sublayer (wall functions, or the
//! "all y+" treatment on a coarse mesh) the wall flux follows a thermal law of the wall:
//! Kader's (1981) single formula for the temperature profile T+(y+, Pr) from the conductive
//! sublayer (T+ = Pr y+) to the log layer (T+ = (Pr_t/κ) ln y+ + β(Pr)), just as Spalding's
//! law does for the velocity.
//!
//! Buoyancy uses the Boussinesq approximation: the density changes only in the gravity term,
//! ρ/ρ₀ = 1 − Σ β_i (φ_i − φ_i,ref), so the momentum equation gains the body force
//! −g Σ β_i (φ_i − φ_i,ref) per unit mass (β is the thermal expansion coefficient 1/T for an
//! ideal gas, or an expansion coefficient for a species or salinity). The constant part ρ₀ g
//! goes into the pressure, so the solver's pressure is the kinematic pressure minus the
//! hydrostatic pressure of the reference state. Valid while β ΔT ≪ 1 (about 0.1 or below).

use crate::field::{Bc, ScalarField};
use crate::ops::{self, Convection};
use crate::simple::Simple;
use crate::solve;
use crate::turbulence::TurbBc;
use crate::{grad, FvMesh, V3};
use fluidcraft_mesh::geom::{dot, norm};
use std::sync::Arc;

/// Turbulent Prandtl number of air and water in boundary layers (Kays 1994).
pub const PRANDTL_T: f64 = 0.85;
/// Turbulent Schmidt number of a dilute species, a common default for free shear flows and
/// dispersion (Tominaga & Stathopoulos 2007 review values from 0.2 to 1.3; 0.7 is typical).
pub const SCHMIDT_T: f64 = 0.7;

/// Condition on one patch for one scalar.
#[derive(Clone)]
pub enum ScalarBc {
    /// Given value (an inlet's temperature, a heated wall's temperature).
    Value(f64),
    /// Given value as a function of the face centre.
    Profile(Arc<dyn Fn(V3) -> f64 + Send + Sync>),
    /// Given flux into the fluid per unit area (kinematic: q/(ρ c_p) for temperature), the
    /// same on every face. Zero is an adiabatic wall or an impermeable one.
    Flux(f64),
    /// Given flux into the fluid as a function of the face centre.
    FluxProfile(Arc<dyn Fn(V3) -> f64 + Send + Sync>),
    /// Convection to the surroundings: flux into the fluid h (φ_ambient − φ_wall), with `h`
    /// the transfer coefficient outside (kinematic: h/(ρ c_p) in m/s for temperature, series
    /// resistances already included) and `ambient` the value outside. The wall value is the
    /// fluid's next to it; the condition is implicit in the boundary coefficients.
    Convection { h: f64, ambient: f64 },
    /// Zero normal gradient (outlets, symmetry planes; also the default for walls).
    ZeroGradient,
}

impl std::fmt::Debug for ScalarBc {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ScalarBc::Value(v) => write!(f, "Value({v})"),
            ScalarBc::Profile(_) => f.write_str("Profile"),
            ScalarBc::Flux(q) => write!(f, "Flux({q})"),
            ScalarBc::FluxProfile(_) => f.write_str("FluxProfile"),
            ScalarBc::Convection { h, ambient } => write!(f, "Convection({h}, {ambient})"),
            ScalarBc::ZeroGradient => f.write_str("ZeroGradient"),
        }
    }
}

/// What a scalar stands for: it decides the defaults of the turbulent Prandtl or Schmidt
/// number and the thermal wall law.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScalarKind {
    /// Temperature (K or °C), the energy equation.
    Temperature,
    /// Passive scalar or dilute species (mass fraction, concentration, age of air, dye).
    Passive,
}

/// Definition of one transported scalar.
#[derive(Clone)]
pub struct ScalarSpec {
    pub name: String,
    pub kind: ScalarKind,
    /// Molecular diffusivity, m²/s (α = ν/Pr for temperature).
    pub diffusivity: f64,
    /// Turbulent Prandtl or Schmidt number (used only with a turbulence model).
    pub turbulent_number: f64,
    /// Starting value everywhere.
    pub initial: f64,
    /// Conditions by patch name. Inlets without one get `initial`, everything else zero
    /// gradient.
    pub bcs: Vec<(String, ScalarBc)>,
    /// Volumetric source (per unit volume and time, kinematic) as a function of position.
    pub source: Option<Arc<dyn Fn(V3) -> f64 + Send + Sync>>,
    /// Keep the values within these bounds (a mass fraction in [0, 1]).
    pub bounds: Option<(f64, f64)>,
}

impl std::fmt::Debug for ScalarSpec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ScalarSpec")
            .field("name", &self.name)
            .field("kind", &self.kind)
            .field("diffusivity", &self.diffusivity)
            .field("turbulent_number", &self.turbulent_number)
            .field("initial", &self.initial)
            .field("bcs", &self.bcs)
            .field("source", &self.source.is_some())
            .field("bounds", &self.bounds)
            .finish()
    }
}

impl ScalarSpec {
    /// Temperature with Prandtl number `pr` for a fluid of kinematic viscosity `nu`.
    pub fn temperature(nu: f64, pr: f64, initial: f64) -> ScalarSpec {
        ScalarSpec {
            name: "T".into(),
            kind: ScalarKind::Temperature,
            diffusivity: nu / pr,
            turbulent_number: PRANDTL_T,
            initial,
            bcs: vec![],
            source: None,
            bounds: None,
        }
    }

    /// A passive scalar with diffusivity `d` (m²/s).
    pub fn passive(name: &str, d: f64, initial: f64) -> ScalarSpec {
        ScalarSpec {
            name: name.into(),
            kind: ScalarKind::Passive,
            diffusivity: d,
            turbulent_number: SCHMIDT_T,
            initial,
            bcs: vec![],
            source: None,
            bounds: None,
        }
    }

    pub fn bc(mut self, patch: &str, bc: ScalarBc) -> ScalarSpec {
        self.bcs.retain(|(p, _)| p != patch);
        self.bcs.push((patch.into(), bc));
        self
    }
}

/// A scalar being solved, with its field.
#[derive(Clone, Debug)]
pub struct Transported {
    pub spec: ScalarSpec,
    pub field: ScalarField,
    /// Flux into the fluid per unit area on `Flux` patches, by patch (None elsewhere).
    pub(crate) flux_in: Vec<Option<f64>>,
    /// Flux into the fluid per unit area at each boundary face on top of its patch's `flux_in`, where
    /// the flux varies over a patch or in time (`FluxProfile`); none otherwise.
    pub(crate) flux_at: Option<Vec<f64>>,
    /// `(h, ambient)` on `Convection` patches, by patch (None elsewhere): the face value is
    /// the ambient one in the matrix, with the conductance of the wall layer and the outside
    /// in series, and the wall value is worked out after each solve.
    pub(crate) robin: Vec<Option<(f64, f64)>>,
    /// Initial residual of the last solve.
    pub residual: f64,
    /// What the scalar is in the fluid that comes in, by boundary face, where it is given: at the inlets, and at the openings
    /// that fluid may leave through as well ([`Simple::set_scalar_backflow`]). None: what comes in is like what is in the cell.
    pub backflow: Vec<Option<f64>>,
    /// A source per unit volume and time in every cell (kinematic, like the spec's), set from
    /// outside between iterations (a gas release that starts and stops); None: no such source.
    pub cell_source: Option<Vec<f64>>,
    /// A source per unit volume and time in every cell (kinematic, like the spec's) that the
    /// physics zones put in and that stays as it is: the heat plants take from the air
    /// ([`crate::vegetation`]); None: no such source.
    pub zone_source: Option<Vec<f64>>,
    /// A compressible gas's pressure work and viscous heating per unit volume and time (K/s for
    /// the temperature), set by the solver itself every outer iteration
    /// ([`Simple::set_energy_source`]); None: no such source.
    pub work_source: Option<Vec<f64>>,
    /// Solved by a model of its own rather than with the other scalars: the mixture model's
    /// dispersed volume fraction ([`crate::mixture`]), which `solve_scalars` leaves alone.
    pub solved_elsewhere: bool,
    /// A source linear in the scalar, set from outside between iterations (the reactions of
    /// [`crate::combustion`]); None: no such source.
    pub linear_source: Option<LinearSource>,
    /// Step in time with backward Euler whatever the run's scheme: a reacting run's gases and
    /// temperature, which BDF2 would carry beyond [0, 1] after a flame crossed a cell in a step.
    pub first_order_time: bool,
}

/// A source per unit volume and time that is linear in the scalar φ (kinematic, like the
/// spec's): S = explicit + implicit φ in every cell, with implicit ≤ 0 going into the matrix
/// (what consumes φ in proportion to it cannot drive it below zero).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LinearSource {
    pub explicit: Vec<f64>,
    pub implicit: Vec<f64>,
}

/// One scalar's share of the Boussinesq buoyancy: ρ/ρ₀ − 1 = −β (φ − φ_ref).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BuoyancyTerm {
    pub scalar: usize,
    /// Expansion coefficient, 1/(unit of the scalar): 1/T for an ideal gas (K), about 2e-4 1/K
    /// for water at 20 °C; negative for a scalar that makes the fluid heavier.
    pub beta: f64,
    /// Reference value at which the density is ρ₀.
    pub reference: f64,
}

/// Boussinesq buoyancy.
#[derive(Clone, Debug, PartialEq)]
pub struct Buoyancy {
    pub gravity: V3,
    pub terms: Vec<BuoyancyTerm>,
}

impl Buoyancy {
    /// Body force per unit mass in every cell, −g Σ β (φ − φ_ref).
    pub fn force(&self, scalars: &[Transported], n: usize) -> Vec<V3> {
        let mut out = vec![[0.0; 3]; n];
        for t in &self.terms {
            let phi = &scalars[t.scalar].field.cells;
            for c in 0..n {
                let b = -t.beta * (phi[c] - t.reference);
                for (o, g) in out[c].iter_mut().zip(self.gravity) {
                    *o += b * g;
                }
            }
        }
        out
    }

    /// Body force on every boundary face, from the scalars' boundary values.
    pub fn boundary_force(&self, scalars: &[Transported], m: &crate::FvMesh) -> Vec<V3> {
        let nb = m.mesh.n_faces() - m.n_internal();
        let mut out = vec![[0.0; 3]; nb];
        for t in &self.terms {
            let phi = &scalars[t.scalar].field.boundary;
            for f in 0..nb {
                let b = -t.beta * (phi[f] - t.reference);
                for (o, g) in out[f].iter_mut().zip(self.gravity) {
                    *o += b * g;
                }
            }
        }
        out
    }
}

/// Kader's (1981) temperature law of the wall: T+ at `y_plus` for molecular Prandtl number
/// `pr`, from the conductive sublayer (Pr y+) to the log layer (2.12 ln y+ + β(Pr)), blended
/// with Kader's weight Γ.
pub fn kader_t_plus(y_plus: f64, pr: f64) -> f64 {
    if y_plus <= 0.0 {
        return 0.0;
    }
    let beta = (3.85 * pr.cbrt() - 1.3).powi(2) + 2.12 * pr.ln();
    let gamma = 0.01 * (pr * y_plus).powi(4) / (1.0 + 5.0 * pr.powi(3) * y_plus);
    pr * y_plus * (-gamma).exp() + (2.12 * (1.0 + y_plus).ln() + beta) * (-1.0 / gamma.max(1e-300)).exp()
}

impl Transported {
    /// The same scalar with one unit in every cell and nothing given at the boundary: what a unit more in every cell
    /// changes, the equation being linear.
    pub(crate) fn of_one(&self) -> Transported {
        let mut one = self.clone();
        one.field.cells.fill(1.0);
        one.field.boundary.fill(0.0);
        for bc in one.field.bcs.iter_mut() {
            if let Bc::Gradient(g) = bc {
                *g = 0.0;
            }
        }
        one.flux_in.iter_mut().flatten().for_each(|q| *q = 0.0);
        one.flux_at = None;
        one.robin.iter_mut().flatten().for_each(|(_, ambient)| *ambient = 0.0);
        one.backflow.iter_mut().flatten().for_each(|v| *v = 0.0);
        one
    }
}

/// The normal distance from the owner's centre to boundary face `f`, and the value of `s` as far from the face as the centre
/// is but straight behind it, with the cells' gradients `g`.
fn behind(m: &FvMesh, s: &Transported, g: &[V3], f: usize) -> (f64, f64) {
    let (c, sf) = (m.mesh.owner()[f], m.mesh.face_areas()[f]);
    let a = norm(sf);
    let n = [sf[0] / a, sf[1] / a, sf[2] / a];
    let dn = dot(m.delta[f], n);
    let tang = [0, 1, 2].map(|j| m.delta[f][j] - dn * n[j]);
    (dn, s.field.cells[c] + dot(g[c], tang))
}

/// Bring the boundary values of `s` up to date: extrapolated on zero-gradient patches, and T_P + q d_n / D_w on given-flux
/// patches (D_w from `dw`, by boundary face).
///
/// A value given at an opening is that of what comes in there; what leaves takes its own along. Where nothing is given, what
/// comes in is like the fluid in the cell behind the face ([`ScalarField::update_carried`]). `flux` carries the scalar.
pub(crate) fn set_boundary(m: &FvMesh, kinds: &[TurbBc], s: &mut Transported, flux: &[f64], dw: &[f64]) {
    let g = grad::least_squares(m, &s.field);
    let ni = m.n_internal();
    for (k, patch) in m.mesh.patches().iter().enumerate() {
        if s.field.bcs[k] != Bc::Fixed || !matches!(kinds[k], TurbBc::Inlet(_)) {
            continue;
        }
        // (an inlet whose speed turns lets the fluid out for a while)
        for f in patch.faces() {
            let (b, leaves) = (f - ni, flux[f] > 0.0);
            if leaves && s.field.shut.is_empty() {
                s.field.shut = vec![false; s.field.boundary.len()];
            }
            if let Some(shut) = s.field.shut.get_mut(b) {
                *shut = leaves;
            }
            if let Some(given) = s.backflow[b].filter(|_| !leaves) {
                s.field.boundary[b] = given;
            }
        }
    }
    s.field.update_carried(m, &g, flux, |f| kinds[m.face_patch[f - ni]] == TurbBc::Wall);
    for (b, given) in s.backflow.iter().enumerate() {
        if let Some(v) = given.filter(|_| flux[ni + b] < 0.0 && *s.field.bc_of(m, ni + b) == Bc::ZeroGradient) {
            s.field.boundary[b] = v;
        }
    }
    for (k, patch) in m.mesh.patches().iter().enumerate() {
        let robin = s.robin[k];
        let Some(q) = s.flux_in[k].or(robin.map(|_| 0.0)) else { continue };
        for f in patch.faces() {
            let q = q + s.flux_at.as_ref().map_or(0.0, |at| at[f - ni]);
            let (dn, tp) = behind(m, s, &g, f);
            let dw = dw[f - ni];
            // convection: the flux through the wall layer and the outside in series
            let q = match robin {
                Some((h, amb)) => (amb - tp) / (dn / dw + 1.0 / h),
                None => q,
            };
            s.field.boundary[f - ni] = tp + q * dn / dw;
        }
    }
}

/// The flux of `s` into the fluid through boundary face `f` per unit area, as its equation has it: `g` are the cells'
/// gradients, `dw` the diffusivity at the face.
pub(crate) fn boundary_flux(m: &FvMesh, s: &Transported, g: &[V3], f: usize, dw: f64) -> f64 {
    let b = f - m.n_internal();
    let k = m.face_patch[b];
    if let Some(q) = s.flux_in[k] {
        return q + s.flux_at.as_ref().map_or(0.0, |at| at[b]);
    }
    // a zero-gradient boundary lets nothing through by definition
    if s.robin[k].is_none() && matches!(s.field.bcs[k], Bc::ZeroGradient | Bc::Empty) {
        return 0.0;
    }
    let (dn, tp) = behind(m, s, g, f);
    match s.robin[k] {
        Some((h, amb)) => (amb - tp) / (dn / dw.max(1e-300) + 1.0 / h),
        None => dw * (s.field.boundary[b] - tp) / dn,
    }
}

impl Simple {
    /// Add a transported scalar; returns its index. Every patch condition must name a patch of
    /// the mesh.
    pub fn add_scalar(&mut self, spec: ScalarSpec) -> Result<usize, String> {
        if self.scalars.iter().any(|s| s.spec.name == spec.name) {
            return Err(format!("scalar {} is already defined", spec.name));
        }
        if spec.diffusivity.is_nan() || spec.diffusivity < 0.0 {
            return Err(format!("scalar {}: diffusivity must be zero or positive", spec.name));
        }
        let m = &self.m;
        for (p, _) in &spec.bcs {
            if m.mesh.patch(p).is_none() {
                return Err(format!("scalar {}: no patch {p}", spec.name));
            }
        }
        let mut field = ScalarField::uniform(m, &spec.name, spec.initial, Bc::ZeroGradient);
        let ni = m.n_internal();
        let mut flux_in = vec![None; m.mesh.patches().len()];
        let mut flux_at: Option<Vec<f64>> = None;
        let mut robin = vec![None; m.mesh.patches().len()];
        let mut backflow = vec![None; m.mesh.n_faces() - ni];
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if field.bcs[k] == Bc::Empty {
                continue;
            }
            let given = spec.bcs.iter().find(|(p, _)| *p == patch.name).map(|b| b.1.clone());
            let bc = match given {
                Some(b) => b,
                None if matches!(self.kinds[k], TurbBc::Inlet(_)) => ScalarBc::Value(spec.initial),
                None => ScalarBc::ZeroGradient,
            };
            // what is given at an opening is that of the fluid that comes in there ([`set_boundary`])
            let opening = self.goes_both_ways(k);
            let mut give = |at: &dyn Fn(V3) -> f64| {
                field.bcs[k] = if opening { Bc::ZeroGradient } else { Bc::Fixed };
                let inflow = opening || matches!(self.kinds[k], TurbBc::Inlet(_));
                for f in patch.faces() {
                    let v = at(m.mesh.face_centres()[f]);
                    field.boundary[f - ni] = v;
                    if inflow {
                        backflow[f - ni] = Some(v);
                    }
                }
            };
            match bc {
                ScalarBc::Value(v) => give(&|_| v),
                ScalarBc::Profile(g) => give(&*g),
                ScalarBc::Flux(q) => {
                    field.bcs[k] = Bc::Gradient(q);
                    flux_in[k] = Some(q);
                }
                ScalarBc::FluxProfile(g) => {
                    field.bcs[k] = Bc::Gradient(0.0);
                    flux_in[k] = Some(0.0);
                    let at = flux_at.get_or_insert_with(|| vec![0.0; m.mesh.n_faces() - ni]);
                    for f in patch.faces() {
                        at[f - ni] = g(m.mesh.face_centres()[f]);
                    }
                }
                ScalarBc::Convection { h, ambient } => {
                    if !(h > 0.0 && h.is_finite()) {
                        return Err(format!("scalar {}: convection on patch {} needs a transfer coefficient above zero", spec.name, patch.name));
                    }
                    field.bcs[k] = Bc::Fixed;
                    robin[k] = Some((h, ambient));
                    for f in patch.faces() {
                        field.boundary[f - ni] = ambient;
                    }
                }
                ScalarBc::ZeroGradient => field.bcs[k] = Bc::ZeroGradient,
            }
        }
        self.scalars.push(Transported {
            spec,
            field,
            flux_in,
            flux_at,
            robin,
            residual: 0.0,
            backflow,
            cell_source: None,
            zone_source: None,
            work_source: None,
            solved_elsewhere: false,
            linear_source: None,
            first_order_time: false,
        });
        Ok(self.scalars.len() - 1)
    }

    /// Index of the scalar called `name`.
    pub fn scalar_index(&self, name: &str) -> Option<usize> {
        self.scalars.iter().position(|s| s.spec.name == name)
    }

    /// The field of the scalar called `name`.
    pub fn scalar(&self, name: &str) -> Option<&ScalarField> {
        self.scalars.iter().find(|s| s.spec.name == name).map(|s| &s.field)
    }

    /// Set the cell values of scalar `i` (an initial field), boundary values follow.
    pub fn set_scalar(&mut self, i: usize, f: impl Fn(V3) -> f64) {
        let cc = self.m.mesh.cell_centres().to_vec();
        let s = &mut self.scalars[i];
        for (c, x) in cc.iter().enumerate() {
            s.field.cells[c] = f(*x);
        }
        s.field.update_boundary(&self.m, None);
    }

    /// Hold scalar `i` at given values on the faces of patch `k` from now on, whatever its
    /// condition was: values set from outside between iterations (the liquid film's surface
    /// temperature on its walls, [`crate::film::case::to_gas`]).
    pub(crate) fn fix_scalar_patch(&mut self, i: usize, k: usize) {
        let ni = self.m.n_internal();
        let faces = self.m.mesh.patches()[k].faces();
        let s = &mut self.scalars[i];
        s.field.bcs[k] = Bc::Fixed;
        s.flux_in[k] = None;
        if let Some(at) = s.flux_at.as_mut() {
            faces.for_each(|f| at[f - ni] = 0.0);
        }
    }

    /// Let the value `value` of scalar `i` flow back in through the faces of `patch` where the
    /// flow turns inwards (an outlet's backflow: fresh air, not what left), keeping zero gradient
    /// where it leaves.
    pub fn set_scalar_backflow(&mut self, i: usize, patch: &str, value: f64) -> Result<(), String> {
        let faces = self.m.mesh.patch(patch).ok_or_else(|| format!("no patch {patch}"))?.faces();
        let ni = self.m.n_internal();
        let s = self.scalars.get_mut(i).ok_or_else(|| format!("no scalar {i}"))?;
        s.backflow[faces.start - ni..faces.end - ni].fill(Some(value));
        Ok(())
    }

    /// Give scalar `i` the value `v` on face `f` from now on: a wall's own, an opening's for the fluid that comes in there.
    pub(crate) fn give_scalar(&mut self, i: usize, f: usize, v: f64) {
        let b = f - self.m.n_internal();
        let leaves = self.flux[f] > 0.0;
        let s = &mut self.scalars[i];
        match &mut s.backflow[b] {
            Some(given) => {
                *given = v;
                if !leaves {
                    s.field.boundary[b] = v;
                }
            }
            None => s.field.boundary[b] = v,
        }
    }

    /// Switch on Boussinesq buoyancy.
    pub fn set_buoyancy(&mut self, b: Buoyancy) -> Result<(), String> {
        for t in &b.terms {
            if t.scalar >= self.scalars.len() {
                return Err(format!("buoyancy: no scalar {}", t.scalar));
            }
        }
        self.buoyancy = Some(b);
        self.scalar_relax = self.scalar_relax.min(crate::simple::BUOYANT_RELAX);
        Ok(())
    }

    /// Diffusivity on each face for scalar `i`: D + ν_t/Sc_t inside, the wall law's effective
    /// diffusivity on fixed-value walls, and 1 on given-flux patches (where the flux itself is
    /// the boundary term).
    pub fn scalar_face_diffusivity(&self, i: usize) -> Vec<f64> {
        // a conductivity or diffusivity that follows the temperature ([`crate::properties`])
        if let Some(g) = self.properties.as_deref().and_then(|p| p.face_diffusivity(self, i)) {
            return g;
        }
        let m = &self.m;
        let s = &self.scalars[i];
        let d = s.spec.diffusivity;
        let mut g = match &self.turbulence {
            Some(t) => {
                let sc = s.spec.turbulent_number;
                ops::interpolate(m, &t.nut().iter().map(|v| d + v / sc).collect::<Vec<f64>>())
            }
            None => ops::uniform_gamma(m, d),
        };
        let ni = m.n_internal();
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if let Some((h, _)) = s.robin[k] {
                // the wall layer (D_w over the half cell) and the outside (h) in series
                for f in patch.faces() {
                    let dw = self.boundary_diffusivity(i, f);
                    let dn = self.face_normal_distance(f);
                    g[f] = dn / (dn / dw.max(1e-300) + 1.0 / h);
                }
            } else if s.flux_in[k].is_some() {
                for f in patch.faces() {
                    g[f] = 1.0;
                }
            } else if self.kinds[k] == TurbBc::Wall {
                for f in patch.faces() {
                    g[f] = self.wall_diffusivity(i, f - ni);
                }
            }
        }
        // variable density: ρ D/ρ_ref for a species; the conductivity k/(ρ_ref c_p) stays for
        // temperature, whose turbulent part ρ ν_t/Pr_t scales with the density
        if let Some(vd) = &self.density {
            // a compressible gas conducts with its viscosity's law of the temperature: k = μ c_p/Pr
            let conduction = vd.compressible.filter(|_| s.spec.kind == ScalarKind::Temperature).map(|c| {
                let mut mu_f = ops::interpolate(m, &vd.mu);
                mu_f[ni..].copy_from_slice(&vd.mu_boundary);
                (mu_f, c.prandtl)
            });
            for (f, gf) in g.iter_mut().enumerate() {
                if self.whole_at_boundary(i, f) {
                    continue;
                }
                let r = vd.faces[f];
                *gf = match (s.spec.kind, &conduction) {
                    (ScalarKind::Temperature, Some((mu_f, pr))) => mu_f[f] / pr + r * (*gf - d),
                    (ScalarKind::Temperature, None) => d + r * (*gf - d),
                    (ScalarKind::Passive, _) => r * *gf,
                };
            }
        }
        // a melting and solidifying fluid conducts like its phases ([`crate::phase_change`])
        if let Some(p) = self.phase_change.as_deref().filter(|p| p.scalar == i) {
            p.scale_diffusivity(m, d, &s.flux_in, &mut g);
        }
        g
    }

    /// Distance from the cell centre to boundary face `f` along its normal.
    pub(crate) fn face_normal_distance(&self, f: usize) -> f64 {
        let m = &self.m;
        let sf = m.mesh.face_areas()[f];
        let a = norm(sf);
        dot(m.delta[f], [sf[0] / a, sf[1] / a, sf[2] / a])
    }

    /// Put the ambient value on the faces of `Convection` patches of scalar `i`, which is what
    /// the matrix is built with (the wall value stays in the field between solves).
    fn convection_faces_to_ambient(&mut self, i: usize) {
        let ni = self.m.n_internal();
        let s = &mut self.scalars[i];
        for (k, patch) in self.m.mesh.patches().iter().enumerate() {
            if let Some((_, amb)) = s.robin[k] {
                for f in patch.faces() {
                    s.field.boundary[f - ni] = amb;
                }
            }
        }
    }

    /// Whether the diffusivity of scalar `i` on face `f` has the gas's density in it already: a wall's
    /// ([`Simple::wall_diffusivity`]), and a face that gives the flux itself or lies in series with
    /// the surroundings.
    pub(crate) fn whole_at_boundary(&self, i: usize, f: usize) -> bool {
        let ni = self.m.n_internal();
        f >= ni && {
            let (s, k) = (&self.scalars[i], self.m.face_patch[f - ni]);
            s.flux_in[k].is_some() || s.robin[k].is_some() || self.kinds[k] == TurbBc::Wall
        }
    }

    /// The molecular part of the diffusivity of scalar `i` on boundary face `b`, and the molecular
    /// viscosity there, both over ρ_ref as the equations have them: k/(ρ_ref c_p) of the
    /// temperature, ρ D/ρ_ref of a mass fraction, and μ/ρ_ref. Their ratio is the Prandtl or
    /// Schmidt number of the fluid at the face.
    fn boundary_laminar(&self, i: usize, b: usize) -> (f64, f64) {
        // a viscosity that follows the shear
        let nu = self.laminar_viscosity.as_ref().map_or(self.settings.nu, |v| v.nu_face[self.m.n_internal() + b]);
        let (own, nu) = self.properties.as_deref().map_or((None, nu), |p| p.at_boundary(self, i, b, nu));
        self.laminar_part(i, own, nu, |d| (d.boundary[b], d.mu_boundary[b]))
    }

    /// The same in cell `c`, whose viscosity is `nu` where it does not follow the temperature.
    fn cell_laminar(&self, i: usize, c: usize, nu: f64) -> (f64, f64) {
        let (own, nu) = self.properties.as_deref().map_or((None, nu), |p| p.in_cell(i, c, nu));
        self.laminar_part(i, own, nu, |d| (d.cells[c], d.mu[c]))
    }

    /// The molecular part of the diffusivity of scalar `i` and the viscosity, over ρ_ref, from `own`,
    /// a diffusivity that follows the temperature, from the viscosity `nu` of a constant density and
    /// from the gas's density and viscosity where it varies.
    fn laminar_part(&self, i: usize, own: Option<f64>, nu: f64, gas: impl Fn(&crate::density::VariableDensity) -> (f64, f64)) -> (f64, f64) {
        let s = &self.scalars[i];
        let d = own.unwrap_or(s.spec.diffusivity);
        let Some(vd) = &self.density else { return (d, nu) };
        let (r, mu) = gas(vd);
        let d = match (s.spec.kind, vd.compressible) {
            (ScalarKind::Passive, _) => r * d,
            // a compressible gas conducts with its viscosity's law of the temperature: k = μ c_p/Pr
            (ScalarKind::Temperature, Some(c)) if own.is_none() => mu / c.prandtl,
            (ScalarKind::Temperature, _) => d,
        };
        (d, mu)
    }

    /// Effective diffusivity of the wall flux through boundary face `b` of a wall, over ρ_ref as
    /// the scalar's equation has it: the molecular one where the sublayer is resolved, ρ_w u_τ d /
    /// (ρ_ref φ+) from Kader's law otherwise.
    ///
    /// The equation, the reported fluxes and the walls that give a heat flux or exchange heat with
    /// their surroundings all take the wall's conduction from here, so that the heat a report has is
    /// the heat the equation has.
    ///
    /// Where the fluid changes between the wall and the cell, φ+ is the one of y+ and of the Prandtl
    /// number at the mean of the two, as the correlations of heat transfer take a fluid at its film
    /// temperature (Kays & Crawford, *Convective Heat and Mass Transfer*): the difference in
    /// temperature lies across the sublayer, and the Prandtl number of water at 80 °C is a third of
    /// that at 20 °C.
    pub(crate) fn wall_diffusivity(&self, i: usize, b: usize) -> f64 {
        let (d, nu) = self.boundary_laminar(i, b);
        let Some(t) = &self.turbulence else { return d };
        let w = &t.wall;
        let Some(j) = w.position(b) else { return d };
        // a rough wall always takes the wall law (its u_τ carries the roughness)
        if (w.treatment == crate::turbulence::WallTreatment::LowYPlus && !w.is_rough(j)) || d <= 0.0 {
            return d;
        }
        let (yp, ut, dist) = (w.y_plus[j], w.u_tau[j], w.faces[j].d);
        if yp <= 0.0 {
            return d;
        }
        let varies = self.density.is_some() || self.properties.is_some() || self.laminar_viscosity.is_some();
        let (law, tp) = if varies {
            // ρ_w u_τ d/ρ_ref is (μ_w/ρ_ref) y+, with y+ of the wall's own fluid. In the sublayer, where
            // φ+ = Pr y+, what follows is the conduction itself, whatever the density and the viscosity
            // (with the reference viscosity in the Prandtl number a wall in a gas twice as hot as the
            // wind conducted half as much again, and one in cold oil four times as much)
            let (dc, nc) = self.cell_laminar(i, w.faces[j].cell, nu);
            let (df, nf) = (0.5 * (d + dc), 0.5 * (nu + nc));
            (nu * yp, kader_t_plus(yp * nu / nf, nf / df))
        } else {
            (ut * dist, kader_t_plus(yp, nu / d))
        };
        if tp <= 0.0 {
            return d;
        }
        (law / tp).max(d)
    }

    /// The diffusivity of the flux of scalar `i` through boundary face `f` over ρ_ref: a wall's
    /// ([`Simple::wall_diffusivity`]), the molecular one elsewhere.
    pub(crate) fn boundary_diffusivity(&self, i: usize, f: usize) -> f64 {
        let b = f - self.m.n_internal();
        if self.kinds[self.m.face_patch[b]] == TurbBc::Wall {
            self.wall_diffusivity(i, b)
        } else {
            self.boundary_laminar(i, b).0
        }
    }

    /// The diffusivity of the flux through every boundary face of the patches that `which` picks by their number, as the
    /// equation of scalar `i` has it (nothing on the others).
    pub(crate) fn wall_diffusivities(&self, i: usize, which: impl Fn(usize) -> bool) -> Vec<f64> {
        let ni = self.m.n_internal();
        let mut dw = vec![0.0; self.m.mesh.n_faces() - ni];
        for (_, patch) in self.m.mesh.patches().iter().enumerate().filter(|(k, _)| which(*k)) {
            for f in patch.faces() {
                dw[f - ni] = self.phase_change_wall(i, f, self.boundary_diffusivity(i, f)).max(1e-300);
            }
        }
        dw
    }

    /// Bring the boundary values of scalar `i`, which `flux` carries, up to date ([`set_boundary`]), with the diffusivities of
    /// the wall law on the walls.
    fn update_scalar_boundary(&mut self, i: usize, flux: &[f64]) {
        let s = &self.scalars[i];
        let dw = self.wall_diffusivities(i, |k| s.flux_in[k].is_some() || s.robin[k].is_some());
        set_boundary(&self.m, &self.kinds, &mut self.scalars[i], flux, &dw);
    }

    /// Solve every scalar once with the current fluxes (one outer iteration's share); `alpha`
    /// under-relaxes steady runs. Returns the largest initial residual.
    pub(crate) fn solve_scalars(&mut self, flux: &[f64], alpha: f64) -> f64 {
        let mut worst: f64 = 0.0;
        self.update_radiation();
        // the parts of the mesh whose level the relaxation would keep back, or that have none (see `simple::steady`)
        let shut = if self.transient.is_none() { self.closed_parts() } else { None };
        let closed = shut.clone().filter(|_| alpha < 1.0 && self.constraint.is_none());
        for i in 0..self.scalars.len() {
            if self.scalars[i].solved_elsewhere {
                continue;
            }
            self.update_scalar_boundary(i, flux);
            // The slopes in the cells are those towards the wall. A wall that exchanges heat with its surroundings has
            // their temperature in the matrix only, behind the conductance of both: taken for the wall's own, it
            // tilted the slopes along slanted cells by all that lies between the two.
            let g = grad::least_squares(&self.m, &self.scalars[i].field);
            let gl = grad::for_convection(&self.m, &self.scalars[i].field, &g, Convection::LimitedLinear);
            let walls = self.scalars[i].robin.iter().any(|r| r.is_some()).then(|| self.scalars[i].field.boundary.clone());
            self.convection_faces_to_ambient(i);
            let gamma = self.scalar_face_diffusivity(i);
            let m = &self.m;
            let vol = m.mesh.cell_volumes();
            let s = &self.scalars[i];
            let mut a = ops::transport_bounded(m, flux, &gamma, &s.field, &g, &gl, self.transient.is_none());
            let scheme = |t: &crate::simple::Transient| if s.first_order_time { ops::TimeScheme::Euler } else { t.scheme };
            if let Some(t) = &self.transient {
                match &self.motion {
                    Some(mm) => a.add(&ops::ddt_moving(
                        m,
                        &s.field,
                        t.dt,
                        scheme(t),
                        1.0,
                        mm.vol_old.as_deref(),
                        mm.vol_old_old.as_deref(),
                    )),
                    None => a.add(&ops::ddt(m, &s.field, t.dt, scheme(t), 1.0)),
                }
            }
            // What the mass balance of every cell leaves open is taken out: what flows in and out at the cell's own temperature neither heats nor cools it.
            let mut open = vec![];
            if let Some(vd) = &self.density {
                // the density in the time term, and the continuity error taken out; the released
                // gas brings no heat of its own (it comes in at the cell's temperature)
                let time = self.transient.as_ref().map(|t| (t.dt, scheme(t)));
                open = vd.continuity_error(m, flux, time, s.spec.kind != ScalarKind::Temperature);
                vd.add_terms(m, &mut a, &s.field, time, &open);
            } else if self.transient.is_none() {
                // The same for a constant density. What the pressure solve leaves of the balance of a cell is little, but it is
                // times the temperature, 300 K, and in a closed room it is as much as its heater gives. In the thinnest cells
                // of a poor mesh it is about as much as flows through them, which took their air far below the coldest.
                open = ops::divergence(m, flux);
                a.diag.iter_mut().zip(&open).for_each(|(d, open)| *d -= open);
            }
            let mut bare = shut.as_ref().map(|_| (a.diag.clone(), a.source.clone()));
            if let Some(src) = &s.spec.source {
                let cc = m.mesh.cell_centres();
                for c in 0..m.n_cells() {
                    a.source[c] += src(cc[c]) * vol[c];
                }
            }
            self.add_radiation_source(i, &mut a);
            if let Some(at) = &s.flux_at {
                let (ni, own, sf) = (m.n_internal(), m.mesh.owner(), m.mesh.face_areas());
                for (b, q) in at.iter().enumerate().filter(|(_, q)| **q != 0.0) {
                    let (c, brings) = (own[ni + b], q * norm(sf[ni + b]));
                    a.source[c] += brings;
                    if let Some((_, source)) = &mut bare {
                        // (what comes through a wall is no source of the cell)
                        source[c] += brings;
                    }
                }
            }
            for cs in s.cell_source.iter().chain(&s.zone_source) {
                for c in 0..m.n_cells() {
                    a.source[c] += cs[c] * vol[c];
                }
            }
            if let Some(ws) = &s.work_source {
                for c in 0..m.n_cells() {
                    a.source[c] += ws[c] * vol[c];
                }
            }
            if let Some(ls) = &s.linear_source {
                for (c, v) in vol.iter().enumerate() {
                    a.source[c] += ls.explicit[c] * v;
                    a.diag[c] -= ls.implicit[c].min(0.0) * v;
                }
            }
            // what each cell is given, and what it takes of its value, besides what it exchanges
            let of_its_own = bare.map(|(mut takes, mut given)| {
                takes.iter_mut().zip(&a.diag).for_each(|(t, d)| *t = d - *t);
                given.iter_mut().zip(&a.source).for_each(|(g, s)| *g = s - *g);
                (given, takes)
            });
            if self.transient.is_none() {
                // While a run looks for its balance more can go out of a cell than comes in. Then all that ties it to anything may be the heat that it
                // conducts, and one iteration takes it anywhere: it goes no further than what flows out would let it.
                if let (Some(shut), Some((_, takes))) = (&shut, &of_its_own) {
                    crate::simple::hold_levels(m, &a, &s.field, shut, takes, &mut open);
                }
                a.relax_held(m, &s.field.cells, alpha, Some(&open));
            }
            if let Some(walls) = walls {
                self.scalars[i].field.boundary = walls;
            }
            let (m, s) = (&self.m, &self.scalars[i]);
            let mut x = s.field.cells.clone();
            if let Some(k) = &self.constraint {
                a.freeze(m, k.frozen(), &x);
            }
            let ctl = self.linear.scalar;
            // a melting and solidifying fluid iterates its latent heat with the temperature
            let info = match self.phase_change.as_deref_mut().filter(|p| p.scalar == i) {
                Some(p) => p.solve(&a, m, &s.field, self.transient.as_ref(), &mut x, &ctl),
                None => solve::bicgstab(&a, m, &mut x, &ctl),
            };
            // (melting goes by its latent heat)
            let level = closed.as_ref().filter(|_| self.phase_change.as_deref().is_none_or(|p| p.scalar != i));
            if let (Some(closed), Some((given, takes))) = (level, &of_its_own) {
                self.level_closed_parts(i, closed, &mut x, given, takes);
            }
            let s = &mut self.scalars[i];
            if let Some((lo, hi)) = s.spec.bounds {
                x.iter_mut().for_each(|v| *v = v.max(lo).min(hi));
            }
            s.field.cells = x;
            s.residual = info.initial_residual;
            worst = worst.max(info.initial_residual);
            self.update_scalar_boundary(i, flux);
        }
        worst
    }

    /// Flux of scalar `i` into the fluid through every face of the wall patches in `patches`,
    /// per unit area and over the (reference) density, as its equation has it: q/(ρ_ref c_p) for
    /// temperature. As (face, flux), positive when the wall heats (or feeds) the fluid.
    pub fn scalar_wall_flux(&self, i: usize, patches: &[&str]) -> Vec<(usize, f64)> {
        let m = &self.m;
        let s = &self.scalars[i];
        let g = grad::least_squares(m, &s.field);
        let mut out = Vec::new();
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if !patches.contains(&patch.name.as_str()) {
                continue;
            }
            for f in patch.faces() {
                let own = if s.robin[k].is_some() { self.boundary_diffusivity(i, f) } else { self.phase_change_wall(i, f, self.boundary_diffusivity(i, f)) };
                out.push((f, boundary_flux(m, s, &g, f, own)));
            }
        }
        out
    }

    /// Net flow of scalar `i` out of the domain through `patches` (convection plus
    /// diffusion), per unit time: Σ F φ_f − D ∂φ/∂n A. For a heat balance or a species budget.
    pub fn scalar_outflow(&self, i: usize, patches: &[&str]) -> f64 {
        let m = &self.m;
        let ni = m.n_internal();
        let s = &self.scalars[i];
        let gamma = self.scalar_face_diffusivity(i);
        // convection patches: the flux is gamma (ambient − cell) / d, the face value is the wall's
        let mut ambient = s.field.clone();
        for (k, patch) in m.mesh.patches().iter().enumerate() {
            if let Some((_, amb)) = s.robin[k] {
                for f in patch.faces() {
                    ambient.boundary[f - ni] = amb;
                }
            }
        }
        let mut diff = ops::laplacian_flux(m, &gamma, &ambient, None);
        if let Some(at) = &s.flux_at {
            let sf = m.mesh.face_areas();
            for (b, q) in at.iter().enumerate() {
                diff[ni + b] += q * norm(sf[ni + b]);
            }
        }
        let mut total = 0.0;
        for patch in m.mesh.patches().iter().filter(|p| patches.contains(&p.name.as_str())) {
            for f in patch.faces() {
                let flux = self.density.as_ref().map_or(self.flux[f], |d| d.mass_flux[f]);
                total += flux * s.field.boundary[f - ni] - diff[f];
            }
        }
        total
    }
}

#[cfg(test)]
mod tests {
    use super::kader_t_plus;

    /// Convection to the surroundings and thin walls on a slab of fluid at rest between a
    /// wall held at `HOT` and a wall with a series resistance outside: in one dimension the heat
    /// flux is exactly ΔT / (L/k + 1/h + t/k_wall), and the wall temperature follows, on cells of
    /// every shape.
    mod series_resistance {
        use crate::scalar::{ScalarBc, ScalarSpec};
        use crate::simple::{FlowBc, Settings, Simple};
        use crate::FvMesh;
        use fluidcraft_case::setup::{ThermalBc, ThinWall};
        use fluidcraft_mesh::block::{BlockMesh, CellShape};
        use fluidcraft_mesh::PatchKind;

        const SHAPES: [CellShape; 4] = [CellShape::Hex, CellShape::Prism, CellShape::Tet, CellShape::Poly];
        const RHO_CP: f64 = 1000.0;
        const ALPHA: f64 = 1e-3; // k = 1 W/(m·K)
        const L: f64 = 0.1;
        const HOT: f64 = 350.0;
        const AMBIENT: f64 = 290.0;
        const AREA: f64 = 0.06 * 0.04;

        /// The slab of cells of `shape` with `cold` as the condition on its X-max wall; returns the heat into the
        /// fluid through it (W/m²) and the temperature of that wall.
        fn solve(shape: CellShape, cold: ScalarBc) -> (f64, f64) {
            let mut b = BlockMesh::new([20, 2, 2], [0.0; 3], [L, 0.06, 0.04]).shape(shape).side(0, "hot", PatchKind::Wall).side(1, "cold", PatchKind::Wall);
            for k in 2..6 {
                b = b.side(k, "sides", PatchKind::Wall);
            }
            let bcs = [("hot", FlowBc::Wall([0.0; 3])), ("cold", FlowBc::Wall([0.0; 3])), ("sides", FlowBc::Wall([0.0; 3]))];
            let mut f = Simple::new(FvMesh::new(b.build().unwrap()), &bcs, Settings { nu: ALPHA, ..Default::default() }).unwrap();
            f.add_scalar(ScalarSpec::temperature(ALPHA, 1.0, AMBIENT).bc("hot", ScalarBc::Value(HOT)).bc("cold", cold)).unwrap();
            for _ in 0..400 {
                f.iterate();
            }
            let ni = f.m.n_internal();
            let sf = f.m.mesh.face_areas();
            let q: Vec<(usize, f64)> = f.scalar_wall_flux(0, &["cold"]);
            let heat: f64 = q.iter().map(|(fc, q)| RHO_CP * q * fluidcraft_mesh::geom::norm(sf[*fc])).sum();
            let tw: Vec<f64> = q.iter().map(|(fc, _)| f.scalars[0].field.boundary[fc - ni]).collect();
            assert!(tw.iter().all(|t| (t - tw[0]).abs() < 1e-5), "{shape:?}: the wall is {tw:?} K");
            (heat / AREA, tw[0])
        }

        fn kinematic(t: ThermalBc, thin: Option<ThinWall>) -> ScalarBc {
            let (h, ambient) = t.outside_resistance(thin).unwrap();
            ScalarBc::Convection { h: h / RHO_CP, ambient }
        }

        fn close(shape: CellShape, a: f64, b: f64) {
            assert!((a / b - 1.0).abs() < 1e-6, "{shape:?}: {a} against {b}");
        }

        /// Up to 0.14.0 the wall lost 7 % too much by these prisms and 2 % by the tetrahedra.
        #[test]
        fn convection_gives_the_series_value() {
            let h = 10.0;
            for shape in SHAPES {
                let (q, tw) = solve(shape, kinematic(ThermalBc::Convection { htc: h, ambient: AMBIENT }, None));
                // the heat flows from the hot wall through L of fluid to the cold wall and out to the
                // surroundings: into the fluid through the cold wall it is negative
                let expect = -(HOT - AMBIENT) / (L / 1.0 + 1.0 / h);
                close(shape, q, expect);
                close(shape, tw - AMBIENT, -expect / h);
            }
        }

        #[test]
        fn a_thin_wall_adds_its_resistance() {
            let h = 10.0;
            let thin = ThinWall { thickness: 0.02, conductivity: 0.2 }; // t/k = 0.1 m²K/W
            for shape in SHAPES {
                let (q, _) = solve(shape, kinematic(ThermalBc::Convection { htc: h, ambient: AMBIENT }, Some(thin)));
                close(shape, q, -(HOT - AMBIENT) / (L + 1.0 / h + 0.1));
                // a temperature behind a thin wall: only the layer is left outside the fluid
                let (q, tw) = solve(shape, kinematic(ThermalBc::Temperature { value: AMBIENT }, Some(thin)));
                let expect = -(HOT - AMBIENT) / (L + 0.1);
                close(shape, q, expect);
                close(shape, tw - AMBIENT, -expect * 0.1);
            }
        }

        #[test]
        fn a_stiff_convection_is_the_fixed_temperature() {
            for shape in SHAPES {
                let (q, tw) = solve(shape, kinematic(ThermalBc::Convection { htc: 1e7, ambient: AMBIENT }, None));
                assert!((q / (-(HOT - AMBIENT) / L) - 1.0).abs() < 2e-6, "{shape:?}: {q} W/m²");
                assert!((tw - AMBIENT).abs() < 0.01, "{shape:?}: {tw} K");
            }
        }
    }

    #[test]
    fn kader_law_has_the_sublayer_and_the_log_layer() {
        // conductive sublayer: T+ = Pr y+
        assert!((kader_t_plus(0.5, 0.71) - 0.355).abs() < 1e-3);
        // log layer: 2.12 ln y+ + β(Pr)
        let pr: f64 = 0.71;
        let beta = (3.85 * pr.cbrt() - 1.3).powi(2) + 2.12 * pr.ln();
        let y: f64 = 300.0;
        assert!((kader_t_plus(y, pr) / (2.12 * (1.0 + y).ln() + beta) - 1.0).abs() < 1e-4);
        // monotonic through the buffer layer
        let mut last = 0.0;
        for k in 1..400 {
            let t = kader_t_plus(k as f64 * 0.5, pr);
            assert!(t > last, "y+ {}", k as f64 * 0.5);
            last = t;
        }
    }
}
