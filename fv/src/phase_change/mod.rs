// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solidification and melting by the enthalpy–porosity method: one continuum that is liquid
//! above its liquidus T_l, solid below its solidus T_s and mushy in between, solved on a fixed
//! grid (Voller & Prakash 1987, Int. J. Heat Mass Transfer 30, 1709–1719; Brent, Voller & Reid
//! 1988, Numer. Heat Transfer 13, 297–318). The case side is [`fluidcraft_case::phase_change`].
//!
//! # Energy
//!
//! The energy equation of the mixture, with the solid at rest and the velocity the superficial
//! (liquid) one, divided by the liquid's ρ_l c_l so that it stays the kinematic temperature
//! equation the other scalars use:
//!
//! ```text
//! ∂/∂t [C(β)(T − T_s)] + ℓ ∂β/∂t + ∇·(u T) = ∇·(α_l κ(β) ∇T) + S
//! ```
//!
//! with ℓ = L/c_l (the latent heat as a temperature, K), C(β) = β + (1−β) ρ_s c_s/(ρ_l c_l) the
//! heat capacity and κ(β) = β + (1−β) k_s/k_l the conductivity relative to the liquid's. The
//! latent heat carried by the flow, ∇·(ρ u L), vanishes because the liquid's velocity field is
//! divergence-free and the solid does not move (Bennon & Incropera 1987, Int. J. Heat Mass
//! Transfer 30, 2161–2170, the mixture equations with a stationary solid); so only ∂β/∂t is
//! left. The flux between a liquid and a solid cell uses the harmonic mean of their
//! conductivities, which keeps the heat flux continuous where the conductivity jumps
//! (Patankar 1980, *Numerical Heat Transfer and Fluid Flow*, §4.2-3).
//!
//! # The liquid fraction
//!
//! β follows the temperature linearly across the melting range, β = F(T) (Voller & Prakash
//! 1987). The latent heat is a source in the temperature equation, linearised about the current
//! fraction β^k as in the source-based method of Voller & Swaminathan (1991, Numer. Heat
//! Transfer B 19, 175–189),
//!
//! ```text
//! β ≈ β^k + F'(T − F⁻¹(β^k)),
//! ```
//!
//! and the temperature and the fraction are iterated within every outer iteration until no
//! cell's fraction changes. The slope F' is 1/(T_l − T_s) in a mushy cell, and also in a solid
//! or liquid cell whose temperature crossed the solidus or the liquidus in the last solve (it
//! starts to melt or to freeze); it is 0 in a cell that is solid below its solidus or liquid
//! above its liquidus. A linearised cell's fraction then follows its new temperature, β = F(T);
//! a cell solved as solid or liquid keeps its fraction, and is linearised in the next solve if
//! its temperature crossed. So the latent heat of a front that moves through several cells in
//! one step is shared out by the solve of the whole field, a Newton iteration on the piecewise
//! linear F with the melting cells taken from the last iterate (FluidCraft's choice), rather
//! than cell by cell, which melts too many cells when several start at once. When the
//! iterations stop, every cell's discrete energy balance holds with β = F(T): the heat put in
//! through the walls is exactly the sensible plus latent heat the cells gained, and the front
//! moves at the speed the latent heat allows.
//!
//! # The solid holds still
//!
//! The mushy zone is a porous medium whose permeability falls to zero as it solidifies: the
//! Carman–Kozeny sink −A_mush (1−β)²/(β³+ε) u in the momentum equations (Brent et al. 1988, eq.
//! 8; ε = 10⁻³), a [`MomentumSource`] here. In the solid it is about 10⁹ 1/s for A_mush =
//! 1.6e6 kg/(m³·s) and water's density, which holds the velocity at zero; in the liquid it
//! vanishes. Natural convection in the melt comes from the Boussinesq buoyancy of the
//! temperature ([`crate::scalar::Buoyancy`]), with the liquid's expansion coefficient.
//!
//! # Turbulence
//!
//! The turbulence equations are not damped explicitly: in the solid the sink holds the velocity
//! at zero, so the shear that produces turbulence vanishes there, and the turbulent part of the
//! heat conduction is taken in proportion to the liquid fraction (none in the solid). Melting
//! driven by natural convection is laminar in the usual benchmarks (gallium and tin cavities,
//! octadecane), which is where the method is validated.
//!
//! # Limits
//!
//! One density for both phases (no shrinkage flow), the solid stationary (no settling
//! crystals), the liquid fraction a function of the temperature alone (no undercooling, no
//! segregation of an alloy's components), transient runs only, no moving or overset meshes.

use crate::field::ScalarField;
use crate::matrix::LduMatrix;
use crate::ops;
use crate::simple::{Simple, Transient};
use crate::solve::{self, Controls, SolveInfo};
use crate::sources::{MomentumSource, SourceContext};
use crate::FvMesh;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use std::sync::{Arc, RwLock};

pub mod case;

#[cfg(test)]
mod tests;

/// Most inner (temperature–fraction) iterations in one outer iteration.
pub const MAX_INNER: usize = 25;

/// The inner iterations stop when no cell's liquid fraction changes by more than this.
pub const BETA_TOLERANCE: f64 = 1e-7;

/// Relative tolerance of the linear solves after the first in an outer iteration: each starts
/// from the last, so the temperature that sets the fraction is converged well below the outer
/// iterations' own tolerance.
const INNER_REL_TOL: f64 = 1e-3;

/// The phase change of a material in the kinematic form the temperature equation takes
/// (everything per unit of the liquid's ρ c).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Properties {
    /// Solidus of the melting range, K (the liquid fraction is 0 below it).
    pub solidus: f64,
    /// Liquidus of the melting range, K (above the solidus; 1 above it).
    pub liquidus: f64,
    /// ℓ = L / c_l, K: the latent heat as a temperature.
    pub latent: f64,
    /// ρ_s c_s / (ρ_l c_l): the solid's heat capacity per unit volume relative to the liquid's.
    pub capacity_ratio: f64,
    /// k_s / k_l.
    pub conductivity_ratio: f64,
    /// A_mush / ρ_l, 1/s: the Carman–Kozeny constant per unit mass.
    pub mushy: f64,
    /// ε of the Carman–Kozeny sink.
    pub epsilon: f64,
}

impl Properties {
    /// The properties of `pc` for a liquid of density `rho` (kg/m³) and heat properties `th`.
    pub fn new(
        pc: &fluidcraft_case::phase_change::PhaseChange,
        rho: f64,
        th: &fluidcraft_case::thermal::ThermalProperties,
    ) -> Result<Properties, String> {
        if let Some(p) = pc.problem() {
            return Err(p);
        }
        if !(rho > 0.0 && th.specific_heat > 0.0 && th.conductivity > 0.0) {
            return Err("phase change needs the liquid's density, specific heat and conductivity above zero".into());
        }
        let (solidus, liquidus) = pc.melting_range();
        Ok(Properties {
            solidus,
            liquidus,
            latent: pc.latent_heat / th.specific_heat,
            capacity_ratio: pc.solid_density(rho) * pc.solid_specific_heat(th)
                / (rho * th.specific_heat),
            conductivity_ratio: pc.solid_conductivity(th) / th.conductivity,
            mushy: pc.mushy_constant() / rho,
            epsilon: fluidcraft_case::phase_change::CARMAN_KOZENY_EPSILON,
        })
    }

    /// What is wrong with the numbers, if anything.
    pub fn problem(&self) -> Option<String> {
        let pos = |v: f64| v.is_finite() && v > 0.0;
        if !(self.solidus.is_finite() && self.liquidus.is_finite() && self.liquidus > self.solidus)
        {
            return Some("phase change: the liquidus must be above the solidus".into());
        }
        if !(pos(self.latent)
            && pos(self.capacity_ratio)
            && pos(self.conductivity_ratio)
            && pos(self.epsilon)
            && self.mushy.is_finite()
            && self.mushy >= 0.0)
        {
            return Some(
                "phase change: the latent heat, the solid's properties and ε must be above zero"
                    .into(),
            );
        }
        None
    }

    /// β = F(T): 0 below the solidus, 1 above the liquidus, linear between.
    pub fn liquid_fraction(&self, t: f64) -> f64 {
        if t <= self.solidus {
            0.0
        } else if t >= self.liquidus {
            1.0
        } else {
            (t - self.solidus) / (self.liquidus - self.solidus)
        }
    }

    /// F⁻¹(β): the temperature on the melting range at liquid fraction `beta`, K.
    pub fn temperature_at(&self, beta: f64) -> f64 {
        self.solidus + beta * (self.liquidus - self.solidus)
    }

    /// dβ/dT of the linearisation for a cell at fraction `beta` and temperature `t`: 0 in a cell
    /// that is solid below the solidus or liquid above the liquidus, 1/(T_l − T_s) otherwise (in
    /// the mushy zone, and in a cell whose temperature crossed the solidus or the liquidus since
    /// its fraction was set).
    pub fn slope(&self, beta: f64, t: f64) -> f64 {
        let settled = (beta <= 0.0 && t <= self.solidus) || (beta >= 1.0 && t >= self.liquidus);
        if settled {
            0.0
        } else {
            1.0 / (self.liquidus - self.solidus)
        }
    }

    /// C(β): heat capacity relative to the liquid's.
    pub fn capacity(&self, beta: f64) -> f64 {
        beta + (1.0 - beta) * self.capacity_ratio
    }

    /// κ(β): conductivity relative to the liquid's.
    pub fn conductivity(&self, beta: f64) -> f64 {
        beta + (1.0 - beta) * self.conductivity_ratio
    }

    /// The Carman–Kozeny sink per unit mass, (A_mush/ρ_l)(1−β)²/(β³+ε), 1/s.
    pub fn sink(&self, beta: f64) -> f64 {
        let b = beta.clamp(0.0, 1.0);
        self.mushy * (1.0 - b) * (1.0 - b) / (b * b * b + self.epsilon)
    }
}

/// The phase change coupled to a flow's temperature: the liquid fraction and its old time
/// levels.
pub struct Coupled {
    pub props: Properties,
    /// Index of the temperature among the flow's scalars.
    pub scalar: usize,
    /// The liquid fraction of every cell, shared with the momentum sink.
    beta: Arc<RwLock<Vec<f64>>>,
    /// The liquid fraction at the previous two time levels.
    beta_old: Vec<f64>,
    beta_old_old: Vec<f64>,
    /// Start time of the step the old levels were set for (NaN: none yet).
    step_time: f64,
    /// Liquid volume at the start of the run, m³.
    pub start_liquid: f64,
    /// Inner iterations of the last outer iteration, and the largest change of the fraction
    /// when they stopped.
    pub last_inner: (usize, f64),
}

impl Coupled {
    /// The liquid fraction of every cell.
    pub fn liquid_fraction(&self) -> Vec<f64> {
        self.beta.read().map(|b| b.clone()).unwrap_or_default()
    }

    /// The liquid volume, m³.
    pub fn liquid_volume(&self, m: &FvMesh) -> f64 {
        let vol = m.mesh.cell_volumes();
        self.beta
            .read()
            .map(|b| b.iter().zip(vol).map(|(b, v)| b * v).sum())
            .unwrap_or(0.0)
    }

    /// The heat in the cells relative to solid at the solidus, divided by the liquid's ρ c:
    /// Σ V [C(β)(T − T_s) + ℓ β], K·m³ (sensible plus latent; times ρ_l c_l it is J).
    pub fn heat_content(&self, m: &FvMesh, t: &[f64]) -> f64 {
        let p = &self.props;
        let vol = m.mesh.cell_volumes();
        let b = self.liquid_fraction();
        (0..m.n_cells())
            .map(|c| vol[c] * (p.capacity(b[c]) * (t[c] - p.solidus) + p.latent * b[c]))
            .sum()
    }

    /// Set the liquid fraction from temperatures `t` (in every time level).
    pub fn reset(&mut self, t: &[f64]) {
        let b: Vec<f64> = t.iter().map(|&t| self.props.liquid_fraction(t)).collect();
        self.beta_old = b.clone();
        self.beta_old_old = b.clone();
        if let Ok(mut w) = self.beta.write() {
            *w = b;
        }
        self.step_time = f64::NAN;
    }

    /// The diffusivity on every face of the temperature, `g` as the liquid has it (`d` its
    /// molecular part), scaled to the conductivity of the phases: the harmonic mean of the two
    /// cells' conductivities on internal faces (Patankar 1980, §4.2-3), the wall cell's on
    /// boundary faces, and the turbulent part in proportion to the liquid fraction. Faces of
    /// given-flux patches (`flux_patch`, whose diffusivity stands for the flux itself) and
    /// faces with liquid on both sides keep their value.
    pub(crate) fn scale_diffusivity(
        &self,
        m: &FvMesh,
        d: f64,
        flux_patch: &[Option<f64>],
        g: &mut [f64],
    ) {
        let Ok(beta) = self.beta.read() else { return };
        let p = &self.props;
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        for f in 0..ni {
            let (bp, bn) = (beta[own[f]], beta[nb[f]]);
            if bp == 1.0 && bn == 1.0 {
                continue;
            }
            let w = m.weight[f];
            let (kp, kn) = (p.conductivity(bp), p.conductivity(bn));
            let kf = kp * kn / ((1.0 - w) * kn + w * kp);
            let bf = w * bp + (1.0 - w) * bn;
            g[f] = d * kf + bf * (g[f] - d);
        }
        for f in ni..m.mesh.n_faces() {
            if flux_patch
                .get(m.face_patch[f - ni])
                .is_some_and(|q| q.is_some())
            {
                continue;
            }
            g[f] = self.wall(own[f], d, g[f]);
        }
    }

    /// The diffusivity of the flux through a boundary face of cell `c`, given the liquid's `dw`
    /// (molecular part `d`): the cell's conductivity, and the turbulent part in proportion to
    /// its liquid fraction.
    pub(crate) fn wall(&self, c: usize, d: f64, dw: f64) -> f64 {
        let Ok(beta) = self.beta.read() else {
            return dw;
        };
        let b = beta[c];
        if b == 1.0 {
            dw
        } else {
            d * self.props.conductivity(b) + b * (dw - d)
        }
    }

    /// Solve the temperature equation `a` (assembled as for a liquid: convection, conduction,
    /// time derivative, sources) for `x`, with the latent heat and the solid's heat capacity,
    /// iterating the liquid fraction as the module documentation describes. `t` is the
    /// temperature field (for its old time levels), `tr` the time stepping. Returns the first
    /// solve's figures, whose initial residual is the outer iterations' measure of convergence.
    /// A steady run has no phase change: the plain solve.
    pub(crate) fn solve(
        &mut self,
        a: &LduMatrix,
        m: &FvMesh,
        t: &ScalarField,
        tr: Option<&Transient>,
        x: &mut [f64],
        ctl: &Controls,
    ) -> SolveInfo {
        let Some(tr) = tr else {
            return solve::bicgstab(a, m, x, ctl);
        };
        if tr.time != self.step_time {
            // a new time step: the last step's fraction becomes the old level
            let now = self.liquid_fraction();
            self.beta_old_old = std::mem::replace(&mut self.beta_old, now);
            self.step_time = tr.time;
        }
        let p = self.props;
        let n = m.n_cells();
        let vol = m.mesh.cell_volumes();
        let (c0, c1, c2) = ops::ddt_coefficients(tr.scheme, t.old_old.is_some());
        let t_old = t.old.as_deref().unwrap_or(&t.cells);
        let t_old_old = t.old_old.as_deref().unwrap_or(t_old);
        let (bo, boo) = (&self.beta_old, &self.beta_old_old);
        let mut beta = self.liquid_fraction();
        let mut first: Option<SolveInfo> = None;
        let mut fp = vec![0.0; n];
        let mut inner = 0;
        let mut change = 0.0;
        for k in 0..MAX_INNER {
            let mut b = a.clone();
            for c in 0..n {
                let kv = vol[c] / tr.dt;
                // the solid's own heat capacity: c₀(C−1)(T − T_s) at the new level (implicit)
                // and the old levels' share
                if p.capacity_ratio != 1.0 {
                    let e = |b: f64| p.capacity(b) - 1.0;
                    b.diag[c] += c0 * e(beta[c]) * kv;
                    b.source[c] += kv
                        * (c0 * e(beta[c]) * p.solidus + c1 * e(bo[c]) * (t_old[c] - p.solidus)
                            - c2 * e(boo[c]) * (t_old_old[c] - p.solidus));
                }
                // the latent heat ℓ (c₀β − c₁β_old + c₂β_old_old) V/Δt, linearised about β^k
                // (in one product, so that it is exactly zero in a liquid that stays liquid)
                fp[c] = p.slope(beta[c], x[c]);
                b.diag[c] += p.latent * c0 * kv * fp[c];
                b.source[c] += p.latent
                    * kv
                    * (c1 * bo[c]
                        - c2 * boo[c]
                        - c0 * (beta[c] - fp[c] * p.temperature_at(beta[c])));
            }
            let ck = if k == 0 {
                *ctl
            } else {
                Controls {
                    rel_tol: INNER_REL_TOL,
                    ..*ctl
                }
            };
            let info = solve::bicgstab(&b, m, x, &ck);
            first.get_or_insert(info);
            inner = k + 1;
            // a linearised cell's fraction follows its new temperature; a cell solved as solid
            // or liquid keeps its own, and is linearised next time if its temperature crossed
            change = 0.0f64;
            for c in 0..n {
                let f = p.liquid_fraction(x[c]);
                let nb = if fp[c] != 0.0 { f } else { beta[c] };
                change = change.max((nb - beta[c]).abs()).max((f - nb).abs());
                beta[c] = nb;
            }
            if change <= BETA_TOLERANCE {
                break;
            }
        }
        self.last_inner = (inner, change);
        if let Ok(mut w) = self.beta.write() {
            *w = beta;
        }
        first.expect("MAX_INNER is at least one")
    }

    /// Write the liquid fraction and its last time level.
    pub fn save(&self, w: &mut Writer) {
        w.f64s("phase_change.beta", &self.liquid_fraction());
        w.f64s("phase_change.beta.old", &self.beta_old);
        w.f64("phase_change.start_liquid", self.start_liquid);
    }

    /// Read what [`Coupled::save`] wrote; a checkpoint without it starts the fraction from the
    /// temperatures `t`.
    pub fn load(&mut self, r: &Reader, t: &[f64]) -> Result<(), CheckpointError> {
        if !r.has("phase_change.beta") {
            self.reset(t);
            return Ok(());
        }
        let beta = r.f64s("phase_change.beta")?;
        if beta.len() != t.len() {
            return Err(CheckpointError::Mismatch(
                "the phase change in the checkpoint is for another mesh".into(),
            ));
        }
        self.beta_old = if r.has("phase_change.beta.old") {
            r.f64s("phase_change.beta.old")?
        } else {
            beta.clone()
        };
        self.beta_old_old = self.beta_old.clone();
        if r.has("phase_change.start_liquid") {
            self.start_liquid = r.f64("phase_change.start_liquid")?;
        }
        if let Ok(mut w) = self.beta.write() {
            *w = beta;
        }
        // the next solve starts a new step and moves the levels on
        self.step_time = f64::NAN;
        Ok(())
    }
}

/// The Carman–Kozeny sink of the mushy zone and the solid (Brent, Voller & Reid 1988).
struct MushySink {
    props: Properties,
    beta: Arc<RwLock<Vec<f64>>>,
}

impl MomentumSource for MushySink {
    fn name(&self) -> &str {
        "Phase change (mushy zone)"
    }

    fn resists(&self) -> bool {
        true
    }

    fn add(&self, _ctx: &SourceContext, _i: usize, _su: &mut [f64], sp: &mut [f64]) {
        let Ok(beta) = self.beta.read() else { return };
        for (s, &b) in sp.iter_mut().zip(beta.iter()) {
            if b < 1.0 {
                *s += self.props.sink(b);
            }
        }
    }
}

impl Simple {
    /// Let the temperature, scalar `scalar` (added with [`Simple::add_scalar`]), melt and
    /// solidify the fluid with `props`: the latent heat in its equation, the solid's
    /// conduction and heat capacity, and the Carman–Kozeny sink in the momentum equations. The
    /// liquid fraction starts from the current temperatures (see
    /// [`Simple::reset_liquid_fraction`] after setting them anew). Transient runs only.
    pub fn set_phase_change(&mut self, scalar: usize, props: Properties) -> Result<(), String> {
        if let Some(p) = props.problem() {
            return Err(p);
        }
        let t = &self
            .scalars
            .get(scalar)
            .ok_or_else(|| format!("phase change: no scalar {scalar}"))?
            .field
            .cells;
        let beta = Arc::new(RwLock::new(Vec::new()));
        let mut pc = Coupled {
            props,
            scalar,
            beta: beta.clone(),
            beta_old: vec![],
            beta_old_old: vec![],
            step_time: f64::NAN,
            start_liquid: 0.0,
            last_inner: (0, 0.0),
        };
        pc.reset(t);
        pc.start_liquid = pc.liquid_volume(&self.m);
        self.add_momentum_source(Box::new(MushySink { props, beta }));
        self.phase_change = Some(Box::new(pc));
        Ok(())
    }

    /// Set the liquid fraction from the temperature as it is now (after the temperature was set
    /// from outside), and count the liquid volume from here.
    pub fn reset_liquid_fraction(&mut self) {
        let Some(pc) = self.phase_change.as_deref_mut() else {
            return;
        };
        pc.reset(&self.scalars[pc.scalar].field.cells);
        pc.start_liquid = pc.liquid_volume(&self.m);
    }

    /// The diffusivity of the flux of scalar `i` through boundary face `f`, given the liquid's
    /// `dw`: the wall cell's conductivity where it is (partly) solid ([`Coupled::wall`]).
    pub(crate) fn phase_change_wall(&self, i: usize, f: usize, dw: f64) -> f64 {
        match self.phase_change.as_deref() {
            Some(p) if p.scalar == i => {
                p.wall(self.m.mesh.owner()[f], self.scalars[i].spec.diffusivity, dw)
            }
            _ => dw,
        }
    }
}
