// SPDX-License-Identifier: AGPL-3.0-or-later
//! Scale-resolving turbulence in free-surface (VOF) runs: LES, DES (DDES, IDDES) and SAS with
//! the water as the main fluid, the momentum convection that goes with them, damping of
//! turbulence at the interface, and the time statistics.
//!
//! **Models.** The models of [`crate::turbulence`] run as they do in single-phase flow, through
//! [`TwoPhase::enable_turbulence`]: they are solved in kinematic form with the volume flux and
//! the water's kinematic viscosity, and their eddy viscosity enters the momentum equation as
//! μ_t = ρ ν_t with the mixture density, so a subgrid or hybrid viscosity in the air is a
//! thousandth of the one in water for the same ν_t. The DES length scale uses the cell size Δ
//! of single-phase runs ([`crate::turbulence::les::cell_sizes`]); LES takes ν_sgs from the
//! resolved velocity field.
//!
//! **Convection.** Resolved eddies need a low-dissipation momentum scheme (central
//! differencing for LES, bounded central differencing for SAS, the hybrid central/upwind blend of Travin, Shur, Strelets &
//! Spalart (2000) for DES; Strelets 2001), which is what single-phase runs use
//! ([`crate::scale_resolving::convection`]). Across the free surface the density jumps by a
//! factor of 1000 and a central scheme oscillates there, so on the faces of cells the surface
//! cuts (0.01 < α < 0.99, [`fluidcraft_case::free_surface_turbulence::INTERFACE_BAND`]) and on
//! the faces next to them the momentum keeps the bounded upwind-biased scheme the VOF solver
//! always used ([`convection`]). Large-eddy simulations with a free surface take the same
//! split between a resolved flow and a sharp surface that is kept apart from the subgrid
//! model's scheme: Lubin, Vincent, Abadie & Caltagirone (2006), "Three-dimensional large-eddy
//! simulation of air entrainment under plunging breaking waves", *Coastal Engineering* 53(8),
//! 631–655; Christensen (2006), "Large eddy simulation of spilling and plunging breakers",
//! *Coastal Engineering* 53(5–6), 463–485; Liovic & Lakehal (2007), "Interface–turbulence
//! interactions in large-scale bubbling processes", *Int. J. Heat Fluid Flow* 28(1), 127–144 and
//! Liovic & Lakehal (2007), "Multi-physics treatment in the vicinity of arbitrarily
//! deformable gas–liquid interfaces", *J. Comput. Phys.* 222(2), 504–535.
//!
//! **Damping at the interface** ([`damping_source`]): the source in ω of Egorov (2004) as
//! Frederix et al. (2018) and Fan & Anglart (2019) write it, weighted by the volume fractions
//! of the two fluids,
//!
//! S_ω = 2 |∇α| Δn β [α ω_w² + (1 − α) ω_a²],  ω_k = B · 6 ν_k / (β Δn²),  β = 0.075,
//!
//! that is A_i = 2 α_i |∇α_i| summed over both fluids (|∇α_a| = |∇α_w|), with Δn = V^(1/3).
//! It drives ω up in the cells the surface cuts and the ones beside them, and ν_t = k/ω down.
//!
//! **Statistics** ([`VofStatistics`]): the single-phase running mean and variance
//! ([`crate::stats`], West 1979) of velocity and pressure, and of the water fraction. Fields for
//! scenes: *Mean velocity*, *Mean pressure*, *Velocity RMS*, *Mean water fraction* and the
//! rest.

use super::inter::TwoPhase;
use crate::field::ScalarField;
use crate::matrix::LduMatrix;
use crate::ops::{self, Convection};
use crate::stats::TimeStatistics;
use crate::turbulence::{les, Model};
use crate::{grad, par, scale_resolving, FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::free_surface_turbulence::INTERFACE_BAND;
use fluidcraft_mesh::geom::{dot, sub};

/// β₁ of k-ω SST, the β of the ω equation near walls and of the damping source.
const BETA_1: f64 = 0.075;

/// What the free-surface run adds to a turbulence model: damping at the interface, the
/// low-dissipation convection and the statistics.
#[derive(Clone, Debug, Default)]
pub struct VofScale {
    /// The damping factor B of the interface source in ω (None: no damping).
    pub damping: Option<f64>,
    /// Momentum convection by the low-dissipation scheme away from the interface (a
    /// scale-resolving model): false keeps the VOF solver's scheme everywhere.
    pub low_dissipation: bool,
    /// The last source added to ω by the damping (1/s², for scenes).
    pub damping_source: Vec<f64>,
    /// Time statistics, if the run gathers them.
    pub statistics: Option<VofStatistics>,
}

/// Running mean and variance of velocity, pressure and the water fraction.
#[derive(Clone, Debug, PartialEq)]
pub struct VofStatistics {
    /// Velocity and pressure (Pa) of [`crate::stats`].
    pub flow: TimeStatistics,
    pub mean_alpha: Vec<f64>,
    /// Weighted sum of the squared fluctuations of the water fraction.
    pub m2_alpha: Vec<f64>,
}

impl VofStatistics {
    /// Statistics of `n` cells that start at time `start`.
    pub fn new(n: usize, start: f64) -> VofStatistics {
        VofStatistics { flow: TimeStatistics::new(n, start), mean_alpha: vec![0.0; n], m2_alpha: vec![0.0; n] }
    }

    /// Add the fields at the end of a step that ended at `time` and lasted `dt` (steps before the
    /// start are skipped, see [`TimeStatistics::add`]).
    pub fn add(&mut self, time: f64, dt: f64, u: [&[f64]; 3], p: &[f64], alpha: &[f64]) {
        let before = self.flow.samples;
        self.flow.add(time, dt, u, p);
        if self.flow.samples == before {
            return;
        }
        let r = dt / self.flow.time;
        for c in 0..self.mean_alpha.len() {
            let d = alpha[c] - self.mean_alpha[c];
            self.mean_alpha[c] += r * d;
            self.m2_alpha[c] += dt * d * d * (1.0 - r);
        }
    }

    /// Fields for scenes as (name, unit, components, values); empty before the first averaged
    /// step. The pressure is in Pa already.
    pub fn fields(&self) -> Vec<(&'static str, &'static str, usize, Vec<f64>)> {
        let mut v = self.flow.fields(1.0);
        if v.is_empty() {
            return v;
        }
        let t = self.flow.time;
        v.push(("Mean water fraction", "", 1, self.mean_alpha.clone()));
        v.push(("Water fraction RMS", "", 1, self.m2_alpha.iter().map(|m| (m / t).max(0.0).sqrt()).collect()));
        v
    }

    pub fn save(&self, w: &mut Writer) {
        self.flow.save(w);
        w.f64s("stats.mean_alpha", &self.mean_alpha);
        w.f64s("stats.m2_alpha", &self.m2_alpha);
    }

    /// Read from a checkpoint, if it has statistics (an older one starts them afresh).
    pub fn load(&mut self, r: &Reader) -> Result<(), CheckpointError> {
        self.flow.load(r)?;
        if r.has("stats.mean_alpha") {
            r.f64s_into("stats.mean_alpha", &mut self.mean_alpha)?;
            r.f64s_into("stats.m2_alpha", &mut self.m2_alpha)?;
        }
        Ok(())
    }
}

/// The cells the free surface cuts: 0.01 < α < 0.99.
pub fn interface_cells(alpha: &[f64]) -> Vec<bool> {
    alpha.iter().map(|&a| a > INTERFACE_BAND.0 && a < INTERFACE_BAND.1).collect()
}

/// How the momentum convection of a scale-resolving run is split between the free surface and
/// the rest of the flow.
pub struct LowDissipation {
    /// The scheme away from the interface: [`Convection::Central`], [`Convection::BoundedCentral`] or
    /// [`Convection::Hybrid`].
    pub scheme: Convection,
    /// The cells the free surface cuts ([`interface_cells`]).
    pub interface: Vec<bool>,
    /// The upwind weight σ per cell of the hybrid scheme (DES), if the model computes one.
    pub sigma: Option<Vec<f64>>,
    /// How far a scheme that weighs goes to linear interpolation at every inner face, one share for all components ([`LowDissipation::weigh`]).
    pub shares: Option<Vec<f64>>,
}

impl LowDissipation {
    /// With a scheme that weighs ([`Convection::weighs`]): the shares of the whole velocity `u` ([`ops::velocity_shares`]). `flux` goes the way of the
    /// flow through the faces, and `slope` gives the gradient of a component that the solver's own scheme takes.
    pub(super) fn weigh(&mut self, m: &FvMesh, flux: &[f64], u: &[ScalarField; 3], slope: impl Fn(usize) -> Vec<V3>) {
        if self.scheme.weighs() && self.sigma.is_none() {
            let grad = [0, 1, 2].map(|i| grad::for_convection(m, &u[i], &slope(i), self.scheme));
            self.shares = Some(ops::velocity_shares(m, flux, u, &grad, self.scheme));
        }
    }
}

/// The explicit correction (the face value minus the upwind one) of `scheme` on internal face
/// `f` for flux `fl`, with the gradient `g` of `phi`. The same forms as [`ops::convection`].
fn face_correction(m: &FvMesh, f: usize, fl: f64, phi: &[f64], g: &[V3], scheme: Convection) -> f64 {
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let (fc, cc) = (m.mesh.face_centres(), m.mesh.cell_centres());
    let (p, n) = (own[f], nb[f]);
    let (up, dn) = if fl >= 0.0 { (p, n) } else { (n, p) };
    let w = m.weight[f];
    let coupled = m.mesh.coupled_face(f).is_some();
    let central = w * phi[p] + (1.0 - w) * phi[n] - phi[up];
    let linear_upwind = || {
        if up == n && coupled {
            dot(g[up], sub(m.mesh.face_centre_seen_by(f, up), cc[up]))
        } else {
            dot(g[up], sub(fc[f], cc[up]))
        }
    };
    let d = || if coupled { m.delta_from(f, up) } else { sub(cc[dn], cc[up]) };
    match scheme {
        Convection::Upwind => 0.0,
        Convection::LinearUpwind => linear_upwind(),
        Convection::Central => central,
        Convection::BoundedCentral | Convection::Hybrid => ops::bounded_central_weight(phi[up], phi[dn], dot(g[up], d())) * central,
        Convection::LimitedLinear => {
            let jump = phi[dn] - phi[up];
            if jump.abs() <= 1e-300 {
                0.0
            } else {
                let r = 2.0 * dot(g[up], d()) / jump - 1.0;
                (2.0 * r).clamp(0.0, 1.0) * central
            }
        }
    }
}

/// ∇·(F φ) for the momentum of a scale-resolving free-surface run: first-order upwind
/// implicitly, and the explicit correction of `biased` (the VOF solver's own scheme, with the
/// plain gradient `gu`) on the faces of interface cells and next to them, and that of the
/// low-dissipation scheme (`low.scheme`, with the cell-limited gradient; for the hybrid scheme the
/// blend (1 − σ) central + σ linear upwind of Travin et al. 2000) on the others. Each cell
/// gathers the corrections of its faces in face order, so the result does not depend on the
/// number of threads.
pub fn convection(m: &FvMesh, flux: &[f64], phi: &ScalarField, gu: &[V3], biased: Convection, low: &LowDissipation) -> LduMatrix {
    let gl = grad::for_convection(m, phi, gu, low.scheme);
    let mut a = ops::convection(m, flux, phi, Convection::Upwind, None);
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let ni = m.n_internal();
    let (fc, cc) = (m.mesh.face_centres(), m.mesh.cell_centres());
    let x = &phi.cells;
    let corr: Vec<f64> = par::map(ni, |f| {
        let (p, n) = (own[f], nb[f]);
        let fl = flux[f];
        if low.interface[p] || low.interface[n] {
            return face_correction(m, f, fl, x, gu, biased);
        }
        match (&low.sigma, low.scheme) {
            (Some(sigma), Convection::Hybrid) => {
                let up = if fl >= 0.0 { p } else { n };
                let coupled = m.mesh.coupled_face(f).is_some();
                let face = if coupled && up == n { m.mesh.face_centre_seen_by(f, up) } else { fc[f] };
                let c_corr = face_correction(m, f, fl, x, &gl, Convection::Central);
                let u_corr = dot(gl[up], sub(face, cc[up]));
                let s = sigma[p].max(sigma[n]).clamp(0.0, 1.0);
                (1.0 - s) * c_corr + s * u_corr
            }
            (_, scheme) => match &low.shares {
                Some(share) => share[f] * face_correction(m, f, fl, x, &gl, Convection::Central),
                None => face_correction(m, f, fl, x, &gl, scheme),
            },
        }
    });
    let src: Vec<f64> = par::map(m.n_cells(), |c| {
        let mut s = 0.0;
        for &f in m.mesh.cell_faces(c) {
            if f >= ni {
                continue;
            }
            if own[f] == c {
                s -= flux[f] * corr[f];
            } else {
                s += flux[f] * corr[f];
            }
        }
        s
    });
    for (a, s) in a.source.iter_mut().zip(&src) {
        *a += s;
    }
    a
}

/// The source in ω (1/s²) of the damping of turbulence at the interface in every cell, for the
/// water fraction `alpha` and its gradient `grad_alpha`, the cell size `dn` (m), the kinematic
/// viscosities of the two fluids and the damping factor `b`: see the module's formula.
pub fn damping_source(alpha: &[f64], grad_alpha: &[V3], dn: &[f64], nu_water: f64, nu_air: f64, b: f64) -> Vec<f64> {
    par::map(alpha.len(), |c| {
        let g = dot(grad_alpha[c], grad_alpha[c]).sqrt();
        if g == 0.0 {
            return 0.0;
        }
        let a = alpha[c].clamp(0.0, 1.0);
        let omega = |nu: f64| b * 6.0 * nu / (BETA_1 * dn[c] * dn[c]);
        let (ww, wa) = (omega(nu_water), omega(nu_air));
        2.0 * g * dn[c] * BETA_1 * (a * ww * ww + (1.0 - a) * wa * wa)
    })
}

/// What a case gives the free-surface solver's turbulence model besides its name.
#[derive(Clone, Debug, Default)]
pub struct ScaleSettings {
    /// Constant of the subgrid model (C_w, C_s): None, the published value.
    pub constant: Option<f64>,
    /// Convective time scale of the flow (body length over speed, s) for the hybrid convection's
    /// blending function; None: leave it to the model.
    pub time_scale: Option<f64>,
    /// The damping factor B of the interface damping; None: no damping.
    pub damping_factor: Option<f64>,
    /// Time statistics from this time (s); None: none.
    pub statistics_start: Option<f64>,
    /// The quadratic constitutive relation, if on.
    pub qcr: Option<fluidcraft_case::turbulence_options::QcrVariant>,
}

impl TwoPhase {
    /// Switch on a turbulence model (RANS, LES, DES or SAS, see [`TwoPhase::enable_turbulence`])
    /// with what a scale-resolving or damped run adds: the model's constants, the damping at the
    /// interface, the low-dissipation convection and the statistics. Fails when the damping or
    /// the quadratic relation is asked of a model that cannot take it.
    pub fn enable_turbulence_with(
        &mut self,
        model: Model,
        treatment: crate::turbulence::WallTreatment,
        inflow: crate::turbulence::Inflow,
        per_inlet: &[(&str, crate::turbulence::Inflow)],
        settings: &ScaleSettings,
    ) -> Result<(), String> {
        self.enable_turbulence(model, treatment, inflow, per_inlet)?;
        if let Some(t) = self.turbulence.as_mut() {
            if model.scale_resolving() {
                t.model.configure(&crate::turbulence::ScaleResolvingSettings { constant: settings.constant, time_scale: settings.time_scale });
            }
            if let Some(q) = settings.qcr {
                if crate::turbulence::qcr::applies(t) {
                    t.qcr = Some(crate::turbulence::qcr::Qcr::new(q));
                }
            }
        }
        if settings.damping_factor.is_some() && !self.turbulence.as_mut().is_some_and(|t| t.model.set_interface_source(None)) {
            return Err(format!("{} has no ω equation, which interface damping adds its source to: use k-ω SST, DES with SST or SST-SAS", model.label()));
        }
        let n = self.m.n_cells();
        self.scale = Some(VofScale {
            damping: settings.damping_factor,
            low_dissipation: model.scale_resolving(),
            damping_source: Vec::new(),
            statistics: settings.statistics_start.map(|t| VofStatistics::new(n, t)),
        });
        Ok(())
    }

    /// Gather time statistics from time `start` (s) on, with or without a turbulence model.
    pub fn enable_statistics(&mut self, start: f64) {
        let n = self.m.n_cells();
        self.scale.get_or_insert_with(VofScale::default).statistics = Some(VofStatistics::new(n, start));
    }

    /// The split of the momentum convection between the interface and the resolved flow, for a
    /// scale-resolving model with the low-dissipation scheme on; `None` otherwise (the VOF
    /// solver's scheme everywhere, bit for bit as before).
    pub(super) fn low_dissipation(&self) -> Option<LowDissipation> {
        self.scale.as_ref().filter(|s| s.low_dissipation)?;
        let t = self.turbulence.as_ref()?;
        let scheme = scale_resolving::convection(t.model.model())?;
        let sigma = (scheme == Convection::Hybrid).then(|| t.model.convection_blend().map(|s| s.to_vec())).flatten();
        Some(LowDissipation { scheme, interface: interface_cells(&self.alpha.cells), sigma, shares: None })
    }

    /// Hand the interface damping's source to the model for its next update; no-op without
    /// damping.
    pub(super) fn apply_interface_damping(&mut self) {
        let Some(b) = self.scale.as_ref().and_then(|s| s.damping) else { return };
        let ph = self.settings.phases;
        let ga = grad::least_squares(&self.m, &self.alpha);
        let dn = les::cell_sizes(&self.m).cube_root;
        let s = damping_source(&self.alpha.cells, &ga, &dn, ph.mu_water / ph.rho_water, ph.mu_air / ph.rho_air, b);
        if let Some(t) = self.turbulence.as_mut() {
            t.model.set_interface_source(Some(s.clone()));
        }
        if let Some(sc) = self.scale.as_mut() {
            sc.damping_source = s;
        }
    }

    /// Add the state at the end of a step (that ended at `time` and lasted `dt`) to the time
    /// statistics, if the run gathers them.
    pub fn add_statistics(&mut self, time: f64, dt: f64) {
        if self.scale.as_ref().is_none_or(|s| s.statistics.is_none()) {
            return;
        }
        let p = self.pressure();
        let (u0, u1, u2) = (&self.u[0].cells, &self.u[1].cells, &self.u[2].cells);
        if let Some(st) = self.scale.as_mut().and_then(|s| s.statistics.as_mut()) {
            st.add(time, dt, [u0, u1, u2], &p, &self.alpha.cells);
        }
    }

    /// The force per unit volume (N/m³) of the quadratic constitutive relation's extra stress in
    /// every cell, if it is on.
    pub(super) fn qcr_force(&self) -> Option<Vec<V3>> {
        let t = self.turbulence.as_ref()?;
        t.qcr_force(&self.m, &self.u, self.turbulence_kinds(), Some(&self.rho))
    }

    /// Fields of the scale-resolving run for scenes: the statistics, the damping's source.
    pub fn scale_fields(&self) -> Vec<(&'static str, &'static str, usize, Vec<f64>)> {
        let mut v = Vec::new();
        if let Some(sc) = &self.scale {
            if let Some(st) = &sc.statistics {
                v.extend(st.fields());
            }
            if !sc.damping_source.is_empty() {
                v.push(("Interface damping source", "1/s²", 1, sc.damping_source.clone()));
            }
            // the model's own fields: the filter width, the DES shielding and LES region
            if let Some(t) = self.turbulence.as_ref().filter(|t| t.model.model().scale_resolving()) {
                for (name, unit, values) in t.model.output_fields() {
                    v.push((name, unit, 1, values.to_vec()));
                }
            }
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    fn mesh() -> FvMesh {
        FvMesh::new(BlockMesh::new([6, 4, 3], [0.0; 3], [3.0, 2.0, 1.5]).build().unwrap())
    }

    fn field(m: &FvMesh, f: impl Fn(V3) -> f64) -> ScalarField {
        let mut s = ScalarField::uniform(m, "phi", 0.0, crate::field::Bc::ZeroGradient);
        for (c, x) in m.mesh.cell_centres().iter().enumerate() {
            s.cells[c] = f(*x);
        }
        s
    }

    #[test]
    fn the_split_convection_is_either_scheme_where_all_cells_are_alike() {
        let m = mesh();
        let phi = field(&m, |x| (1.7 * x[0]).sin() + 0.3 * x[1] * x[2]);
        let u = ops::flux_of(&m, |x| [1.0 + 0.2 * x[1], 0.3, 0.1 * x[0]]);
        let gu = grad::least_squares(&m, &phi);
        let n = m.n_cells();
        // every cell an interface cell: the biased scheme, as ops::convection builds it
        let all = LowDissipation { scheme: Convection::BoundedCentral, interface: vec![true; n], sigma: None, shares: None };
        let a = convection(&m, &u, &phi, &gu, Convection::LinearUpwind, &all);
        let b = ops::convection(&m, &u, &phi, Convection::LinearUpwind, Some(&gu));
        for c in 0..n {
            assert!((a.source[c] - b.source[c]).abs() < 1e-12 * (1.0 + b.source[c].abs()), "{c}: {} {}", a.source[c], b.source[c]);
            assert_eq!(a.diag[c], b.diag[c]);
        }
        // none: the low-dissipation scheme with the cell-limited gradient
        let none = LowDissipation { scheme: Convection::BoundedCentral, interface: vec![false; n], sigma: None, shares: None };
        let a = convection(&m, &u, &phi, &gu, Convection::LinearUpwind, &none);
        let gl = grad::cell_limited(&m, &phi, &gu);
        let b = ops::convection(&m, &u, &phi, Convection::BoundedCentral, Some(&gl));
        for c in 0..n {
            assert!((a.source[c] - b.source[c]).abs() < 1e-12 * (1.0 + b.source[c].abs()), "{c}");
        }
        // hybrid with the blend of the model
        let sigma: Vec<f64> = (0..n).map(|c| (c % 3) as f64 / 2.0).collect();
        let hy = LowDissipation { scheme: Convection::Hybrid, interface: vec![false; n], sigma: Some(sigma.clone()), shares: None };
        let a = convection(&m, &u, &phi, &gu, Convection::LinearUpwind, &hy);
        let b = ops::convection_hybrid(&m, &u, &phi, &gl, &sigma);
        for c in 0..n {
            assert!((a.source[c] - b.source[c]).abs() < 1e-12 * (1.0 + b.source[c].abs()), "{c}");
        }
    }

    /// Water that goes round at the same speed everywhere: from cell to cell its velocity changes evenly, so away from the surface the bounded scheme is plain central
    /// differencing. Each component by itself has its largest value where the stream runs along an axis, and falls back to upwind there.
    #[test]
    fn the_low_dissipation_scheme_weighs_the_whole_velocity() {
        let m = FvMesh::new(BlockMesh::new([12, 8, 2], [0.0; 3], [3.0, 2.0, 0.5]).build().unwrap());
        let round = |x: V3| {
            let (a, b) = (x[0] - 1.5, x[1] + 2.0);
            let r = (a * a + b * b).sqrt();
            [-b / r, a / r, 0.0]
        };
        let u = [0, 1, 2].map(|i| {
            let mut s = ScalarField::uniform(&m, "u", 0.0, crate::field::Bc::Fixed);
            s.cells = m.mesh.cell_centres().iter().map(|x| round(*x)[i]).collect();
            s.boundary = m.mesh.face_centres()[m.n_internal()..].iter().map(|x| round(*x)[i]).collect();
            s
        });
        let flux = ops::flux_of(&m, round);
        let slope = |i: usize| grad::least_squares(&m, &u[i]);
        let mut low = LowDissipation { scheme: Convection::BoundedCentral, interface: vec![false; m.n_cells()], sigma: None, shares: None };
        let most = |low: &LowDissipation| {
            let off = |i: usize| {
                let (a, b) = (convection(&m, &flux, &u[i], &slope(i), Convection::LinearUpwind, low), ops::convection(&m, &flux, &u[i], Convection::Central, None));
                a.source.iter().zip(&b.source).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
            };
            off(0).max(off(1))
        };
        let by_components = most(&low);
        low.weigh(&m, &flux, &u, slope);
        let whole = most(&low);
        assert!(whole < 1e-15 && by_components > 1e-5, "{whole:e} from central differencing, and {by_components:e} with each component by itself");
    }

    /// The hybrid scheme of a DES is plain central differencing where the model gives no upwind weight and linear upwind
    /// where it gives all of it (its central part was the bounded central scheme until 2026-12-18, which goes to upwind at
    /// every extremum of the field: the sine below has one).
    #[test]
    fn the_hybrid_scheme_is_plain_central_without_upwind_weight_and_linear_upwind_with_all_of_it() {
        let m = mesh();
        let phi = field(&m, |x| (1.7 * x[0]).sin() + 0.3 * x[1] * x[2]);
        let u = ops::flux_of(&m, |x| [1.0 + 0.2 * x[1], 0.3, 0.1 * x[0]]);
        let gu = grad::least_squares(&m, &phi);
        let gl = grad::cell_limited(&m, &phi, &gu);
        let n = m.n_cells();
        for (weight, scheme) in [(0.0, Convection::Central), (1.0, Convection::LinearUpwind)] {
            let a = ops::convection_hybrid(&m, &u, &phi, &gl, &vec![weight; n]);
            let b = ops::convection(&m, &u, &phi, scheme, Some(&gl));
            for c in 0..n {
                assert!((a.source[c] - b.source[c]).abs() < 1e-12 * (1.0 + b.source[c].abs()), "weight {weight}, cell {c}: {} {}", a.source[c], b.source[c]);
                assert_eq!(a.diag[c], b.diag[c]);
            }
        }
        // and the bounded scheme is not that: the sine's extremum makes it go to upwind
        let bounded = ops::convection(&m, &u, &phi, Convection::BoundedCentral, Some(&gl));
        let central = ops::convection(&m, &u, &phi, Convection::Central, Some(&gl));
        assert!((0..n).any(|c| (bounded.source[c] - central.source[c]).abs() > 1e-3), "the field does not separate the bounded scheme from the central one");
    }

    #[test]
    fn interface_cells_and_the_damping_source() {
        assert_eq!(interface_cells(&[0.0, 0.005, 0.02, 0.5, 0.98, 0.995, 1.0]), vec![false, false, true, true, true, false, false]);
        // a sharp surface across 1 cm cells: |∇α| = 100 /m
        let g = vec![[0.0, 100.0, 0.0]; 3];
        let dn = vec![0.01; 3];
        let s = damping_source(&[1.0, 0.5, 0.0], &g, &dn, 1e-6, 1.5e-5, 10.0);
        let w = |nu: f64| 10.0 * 6.0 * nu / (0.075 * 1e-4);
        assert!((s[0] - 2.0 * 100.0 * 0.01 * 0.075 * w(1e-6).powi(2)).abs() < 1e-9 * s[0].max(1.0));
        assert!((s[2] - 2.0 * 100.0 * 0.01 * 0.075 * w(1.5e-5).powi(2)).abs() < 1e-9 * s[2]);
        assert!(s[1] > s[0] && s[1] < s[2] * 1.0001 + s[0]);
        // no interface, no source; the source grows with B squared
        assert_eq!(damping_source(&[1.0], &[[0.0; 3]], &[0.01], 1e-6, 1.5e-5, 10.0), vec![0.0]);
        let s2 = damping_source(&[1.0], &[[0.0, 100.0, 0.0]], &[0.01], 1e-6, 1.5e-5, 20.0);
        assert!((s2[0] / s[0] - 4.0).abs() < 1e-12);
    }

    #[test]
    fn statistics_of_a_steady_field_are_the_field() {
        let mut st = VofStatistics::new(2, 0.0);
        for k in 1..=5 {
            st.add(0.1 * k as f64, 0.1, [&[1.0, 2.0], &[0.5, -0.5], &[0.0, 0.0]], &[100.0, 200.0], &[1.0, 0.3]);
        }
        assert_eq!(st.flow.samples, 5);
        assert!((st.mean_alpha[1] - 0.3).abs() < 1e-14 && st.m2_alpha[1].abs() < 1e-14);
        assert!((st.flow.mean_u[0][1] - 2.0).abs() < 1e-14 && (st.flow.mean_p[1] - 200.0).abs() < 1e-12);
        let f = st.fields();
        let get = |n: &str| f.iter().find(|x| x.0 == n).unwrap().3.clone();
        assert_eq!(get("Mean water fraction"), st.mean_alpha);
        assert!(get("Velocity RMS").iter().all(|v| v.abs() < 1e-7));
        assert!(get("Water fraction RMS").iter().all(|v| v.abs() < 1e-7));
    }
}
