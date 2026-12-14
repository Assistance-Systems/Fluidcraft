// SPDX-License-Identifier: AGPL-3.0-or-later
//! Cavitation: liquid turns into vapour where its pressure falls below the vapour pressure, and
//! back into liquid where the pressure rises above it again.
//!
//! The two phases of [`super::inter::TwoPhase`] are the liquid (α = 1) and its vapour (α = 0),
//! one mixture as for a free surface. A mass-transfer model gives the rate ṁ (kg/(m³ s),
//! positive where liquid evaporates) from the liquid fraction and the absolute pressure. With
//! constant phase densities the two phase equations are
//!
//! ```text
//! ∂α/∂t + ∇·(α u) = −ṁ/ρ_l,      ∂(1−α)/∂t + ∇·((1−α) u) = ṁ/ρ_v,
//! ```
//!
//! and their sum is the continuity equation of the mixture with a volume source,
//! ∇·u = ṁ (1/ρ_v − 1/ρ_l): a kilogram of water that boils at 20 °C takes 58 000 times the
//! room it had.
//!
//! Each time step:
//!
//! 1. α is moved with the face fluxes of the last pressure solve by u·∇α
//!    ([`alpha::advance_divergent`]), which stays bounded however much the mixture expands.
//!    Then the compensation α ∇·u that this form adds is taken out again, together with the
//!    liquid that evaporated (−ṁ/ρ_l Δt, with the ṁ of that pressure solve, the one its fluxes
//!    carry). Together this is the conservative update of the α equation, so the liquid is
//!    conserved exactly: what a cell loses flowed out or evaporated.
//! 2. The pressure equation gets the volume source with ṁ linearised in the pressure,
//!    ṁ ≈ s₀ + a (p_v − p) with a ≥ 0, the secant through ṁ(p_v) = 0
//!    ([`MassTransfer::linearise`]).
//!    The implicit part adds a V (1/ρ_v − 1/ρ_l) to the diagonal, so where the model is fast the
//!    pressure settles at the vapour pressure inside the cavity, as in a real one, instead of
//!    swinging about it from step to step. Each corrector re-linearises about its predecessor;
//!    the rate of the last one is what the face fluxes carry and what the next α step uses.
//!
//! The rate limit: ṁ is taken as ṁ / (1 + Δt |ṁ| w / α_d), the rate of an implicit (backward
//! Euler) step of the transfer alone, with w = α/ρ_v + (1 − α)/ρ_l the change of α per
//! kilogram transferred and α_d the share that gives (the liquid where it evaporates, the
//! vapour where it condenses). A cell can then neither evaporate more liquid in one step than
//! it holds nor condense more vapour, however fast the model, and the next α step stays inside
//! [0, 1] unless the flow moved the interface through the cell in the same step. There α is
//! clipped to [0, 1] and the liquid volume that adds or removes is booked in
//! [`Cavitation::clipped`] (the volume monitor shows it).
//!
//! The models use absolute pressures: p = p_ref + p_gauge, with the reference ("operating")
//! pressure p_ref, as the ideal gas does.
//!
//! Sources (clean room, papers and theory guides only):
//! * G. H. Schnerr, J. Sauer, *Physical and numerical modeling of unsteady cavitation dynamics*,
//!   4th Int. Conf. on Multiphase Flow (ICMF 2001), New Orleans, 2001.
//! * P. J. Zwart, A. G. Gerber, T. Belamri, *A two-phase flow model for predicting cavitation
//!   dynamics*, 5th Int. Conf. on Multiphase Flow (ICMF 2004), Yokohama, 2004.
//! * C. L. Merkle, J. Feng, P. E. O. Buelow, *Computational modeling of the dynamics of sheet
//!   cavitation*, 3rd Int. Symp. on Cavitation (CAV 1998), Grenoble, 1998.
//! * R. F. Kunz, D. A. Boger, D. R. Stinebring, T. S. Chyczewski, J. W. Lindau, H. J. Gibeling,
//!   S. Venkateswaran, T. R. Govindan, *A preconditioned Navier–Stokes method for two-phase
//!   flows with application to cavitation prediction*, Computers & Fluids 29 (2000) 849–875.
//! * C. E. Brennen, *Cavitation and Bubble Dynamics*, Oxford University Press, 1995 (Rayleigh
//!   bubble growth, cavitation number).

use super::alpha::{self, AlphaSettings, AlphaStats};
use super::inter::{Phases, TwoPhase};
use crate::field::ScalarField;
use crate::matrix::LduMatrix;
use crate::FvMesh;
use fluidcraft_case::{Issue, NodePath};
use std::f64::consts::PI;

/// How fast liquid turns into vapour and back ("cavitation model" in STAR-CCM+ and Fluent).
/// Rates are in kg/(m³ s), positive where liquid evaporates; α_l is the liquid fraction,
/// α_v = 1 − α_l the vapour fraction, Δp = p_v − p.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MassTransfer {
    /// Schnerr & Sauer (2001): the vapour is `bubble_density` bubbles per m³ of liquid, which
    /// grow and shrink at the Rayleigh speed √(2/3 |Δp| / ρ_l):
    /// ṁ = (ρ_v ρ_l / ρ) α_v α_l (3/R_B) √(2/3 |Δp| / ρ_l) sign(Δp), with
    /// R_B = (3 α_v / (4π n₀ α_l))^{1/3}. The nuclei a liquid always holds (radius
    /// `nucleus_radius`) count as vapour where it evaporates, α_v ≥ n₀ (4/3)π R₀³ /
    /// (1 + n₀ (4/3)π R₀³), so pure liquid can start to cavitate (FluidCraft's reading of the
    /// model's initial nuclei content).
    SchnerrSauer {
        bubble_density: f64,
        nucleus_radius: f64,
    },
    /// Zwart, Gerber & Belamri (2004): bubbles of radius `bubble_radius` grow from nucleation
    /// sites that fill `nucleation_fraction` of the liquid:
    /// evaporation F_vap 3 r_nuc α_l ρ_v / R_B √(2/3 Δp / ρ_l) where Δp > 0,
    /// condensation F_cond 3 α_v ρ_v / R_B √(2/3 |Δp| / ρ_l) where Δp < 0.
    Zwart {
        nucleation_fraction: f64,
        bubble_radius: f64,
        evaporation: f64,
        condensation: f64,
    },
    /// Kunz et al. (2000), empirical: evaporation C_dest ρ_v α_l Δp / (q∞ t∞) where Δp > 0
    /// (the evaporation of Merkle et al. 1998), condensation C_prod ρ_v α_l² α_v / t∞ (a
    /// simplified Ginzburg–Landau potential) where Δp < 0 (here only there, so that a cell
    /// either evaporates or condenses), with q∞ = ½ ρ_l U∞² and t∞ = L/U∞. The empirical
    /// models are written with different density factors in the literature, and their
    /// constants belong to the form they were fitted with: these are the mass rates above.
    Kunz { evaporation: f64, condensation: f64 },
    /// Merkle, Feng & Buelow (1998), empirical: evaporation C_dest ρ_v α_l Δp / (q∞ t∞) where
    /// Δp > 0, condensation C_prod ρ_v α_v |Δp| / (q∞ t∞) where Δp < 0 (linear in the pressure
    /// on both sides; density factors as for [`MassTransfer::Kunz`]).
    Merkle { evaporation: f64, condensation: f64 },
}

impl MassTransfer {
    /// Schnerr–Sauer with n₀ = 10¹³ bubbles per m³ of liquid and nuclei of 1 µm radius.
    pub fn schnerr_sauer() -> MassTransfer {
        MassTransfer::SchnerrSauer {
            bubble_density: 1e13,
            nucleus_radius: 1e-6,
        }
    }

    /// Zwart–Gerber–Belamri with the authors' constants: nucleation sites 5·10⁻⁴ of the liquid,
    /// bubbles of 1 µm, F_vap = 50, F_cond = 0.01.
    pub fn zwart() -> MassTransfer {
        MassTransfer::Zwart {
            nucleation_fraction: 5e-4,
            bubble_radius: 1e-6,
            evaporation: 50.0,
            condensation: 0.01,
        }
    }

    /// Kunz with C_dest = 9·10⁵ and C_prod = 3·10⁴, the values usually quoted from Kunz et al.
    /// (2000) for head forms and cylinders: fast transfer, the cavity stays near the vapour
    /// pressure. Calibrate them against a validation case before trusting cavity lengths.
    pub fn kunz() -> MassTransfer {
        MassTransfer::Kunz {
            evaporation: 9e5,
            condensation: 3e4,
        }
    }

    /// Merkle with the evaporation of [`MassTransfer::kunz`] (C_dest = 9·10⁵) and C_prod =
    /// 3·10⁴, which condenses at a pressure ½ ρ_l U∞² above p_v as fast as Kunz's condensation
    /// in a half-full cell (FluidCraft's choice; calibrate it).
    pub fn merkle() -> MassTransfer {
        MassTransfer::Merkle {
            evaporation: 9e5,
            condensation: 3e4,
        }
    }

    /// The name to show.
    pub fn label(&self) -> &'static str {
        match self {
            MassTransfer::SchnerrSauer { .. } => "Schnerr–Sauer",
            MassTransfer::Zwart { .. } => "Zwart–Gerber–Belamri",
            MassTransfer::Kunz { .. } => "Kunz",
            MassTransfer::Merkle { .. } => "Merkle",
        }
    }

    /// Whether the empirical rates need the reference speed and length (Kunz, Merkle).
    pub fn needs_time_scale(&self) -> bool {
        matches!(
            self,
            MassTransfer::Kunz { .. } | MassTransfer::Merkle { .. }
        )
    }

    /// What is wrong with the constants, if anything.
    pub fn problem(&self) -> Option<String> {
        let ok = |x: f64| x.is_finite() && x > 0.0;
        let bad = match *self {
            MassTransfer::SchnerrSauer {
                bubble_density,
                nucleus_radius,
            } => !(ok(bubble_density) && ok(nucleus_radius)),
            MassTransfer::Zwart {
                nucleation_fraction,
                bubble_radius,
                evaporation,
                condensation,
            } => {
                !(ok(nucleation_fraction)
                    && nucleation_fraction < 1.0
                    && ok(bubble_radius)
                    && ok(evaporation)
                    && ok(condensation))
            }
            MassTransfer::Kunz {
                evaporation,
                condensation,
            }
            | MassTransfer::Merkle {
                evaporation,
                condensation,
            } => !(ok(evaporation) && ok(condensation)),
        };
        bad.then(|| "the cavitation model's constants must be numbers above zero (a nucleation fraction below one)".to_string())
    }

    /// The rate ṁ (kg/(m³ s), + where liquid evaporates) at liquid fraction `a` and absolute
    /// pressure `p`.
    pub fn rate(&self, a: f64, p: f64, k: &TransferScales) -> f64 {
        let al = a.clamp(0.0, 1.0);
        let av = 1.0 - al;
        let dp = k.vapour_pressure - p;
        if dp == 0.0 || !dp.is_finite() {
            return 0.0;
        }
        let (rl, rv) = (k.rho_l, k.rho_v);
        // Rayleigh's growth speed of a bubble, √(2/3 |p_v − p| / ρ_l)
        let rayleigh = (2.0 / 3.0 * dp.abs() / rl).sqrt();
        match *self {
            MassTransfer::SchnerrSauer {
                bubble_density: n0,
                nucleus_radius: r0,
            } => {
                let nuclei = n0 * 4.0 / 3.0 * PI * r0.powi(3);
                let a_nuc = nuclei / (1.0 + nuclei);
                let avs = av.max(a_nuc);
                let rb = (3.0 * avs / (4.0 * PI * n0 * (1.0 - avs).max(1e-12))).cbrt();
                let rho = al * rl + av * rv;
                let base = rv * rl / rho * al * 3.0 / rb * rayleigh;
                if dp > 0.0 {
                    base * avs
                } else {
                    -base * av
                }
            }
            MassTransfer::Zwart {
                nucleation_fraction: rn,
                bubble_radius: rb,
                evaporation: fv,
                condensation: fc,
            } => {
                if dp > 0.0 {
                    fv * 3.0 * rn * al * rv / rb * rayleigh
                } else {
                    -fc * 3.0 * av * rv / rb * rayleigh
                }
            }
            MassTransfer::Kunz {
                evaporation: cd,
                condensation: cp,
            } => {
                if dp > 0.0 {
                    cd * rv * al * dp / (k.q_inf * k.t_inf)
                } else {
                    -cp * rv * al * al * av / k.t_inf
                }
            }
            MassTransfer::Merkle {
                evaporation: cd,
                condensation: cp,
            } => {
                if dp > 0.0 {
                    cd * rv * al * dp / (k.q_inf * k.t_inf)
                } else {
                    -cp * rv * av * (-dp) / (k.q_inf * k.t_inf)
                }
            }
        }
    }

    /// ṁ ≈ s₀ + a (p_v − p) about the state (`al`, `p`), as (s₀, a) with a ≥ 0: the secant
    /// through ṁ(p_v) = 0, with |p_v − p| at least `min_dp` (s₀ = 0). It equals the model's
    /// rate at `p` and vanishes at the vapour pressure, so the pressure feeds back on the rate
    /// even where the model's rate does not depend on it (Kunz's condensation): a cell that
    /// condenses too fast pulls its pressure towards p_v and slows down, instead of switching
    /// between condensing and evaporating from one corrector to the next.
    pub fn linearise(&self, al: f64, p: f64, k: &TransferScales, min_dp: f64) -> (f64, f64) {
        let dp = k.vapour_pressure - p;
        let d = if dp.abs() >= min_dp {
            dp
        } else if dp < 0.0 {
            -min_dp
        } else {
            min_dp
        };
        let m = self.rate(al, k.vapour_pressure - d, k);
        (0.0, (m / d).max(0.0))
    }
}

/// The scales the rates need besides the cell's state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TransferScales {
    pub rho_l: f64,
    pub rho_v: f64,
    /// Vapour pressure, Pa (absolute).
    pub vapour_pressure: f64,
    /// ½ ρ_l U∞², Pa.
    pub q_inf: f64,
    /// L/U∞, s.
    pub t_inf: f64,
}

/// Cavitation in a [`super::inter::TwoPhase`] whose phases are a liquid (α = 1) and its vapour.
#[derive(Clone, Debug)]
pub struct Cavitation {
    pub model: MassTransfer,
    /// Vapour pressure of the liquid, Pa (absolute).
    pub vapour_pressure: f64,
    /// Absolute pressure at gauge pressure 0 ("Reference pressure", "Operating pressure"), Pa.
    pub reference_pressure: f64,
    /// Speed U∞ (m/s) and length L (m) of the empirical models' time scale L/U∞ and of the
    /// cavitation number.
    pub reference_speed: f64,
    pub reference_length: f64,
    /// Smallest |p − p_v| the secant of the pressure equation takes, Pa.
    pub min_pressure_difference: f64,
    /// ṁ of every cell from the last pressure solve, kg/(m³ s), + where liquid evaporates.
    pub rate: Vec<f64>,
    /// Liquid volume the rates turned into vapour (+) or back (−) since the start, m³.
    pub transferred: f64,
    /// Liquid volume the last α step's rates turned into vapour, m³.
    pub last_transferred: f64,
    /// Liquid volume that keeping α inside [0, 1] added (+) or removed (−) since the start, m³
    /// (see the module documentation).
    pub clipped: f64,
}

impl Cavitation {
    pub fn new(
        model: MassTransfer,
        vapour_pressure: f64,
        reference_pressure: f64,
        reference_speed: f64,
        reference_length: f64,
        cells: usize,
    ) -> Cavitation {
        Cavitation {
            model,
            vapour_pressure,
            reference_pressure,
            reference_speed,
            reference_length,
            min_pressure_difference: 1.0,
            rate: vec![0.0; cells],
            transferred: 0.0,
            last_transferred: 0.0,
            clipped: 0.0,
        }
    }

    /// The scales of the rates for the phases `ph` (liquid = "water", vapour = "air").
    pub fn scales(&self, ph: &Phases) -> TransferScales {
        let u = self.reference_speed.max(1e-12);
        TransferScales {
            rho_l: ph.rho_water,
            rho_v: ph.rho_air,
            vapour_pressure: self.vapour_pressure,
            q_inf: 0.5 * ph.rho_water * u * u,
            t_inf: self.reference_length.max(1e-12) / u,
        }
    }

    /// The cavitation number σ = (p − p_v) / (½ ρ_l U∞²) of the gauge pressure `gauge`.
    pub fn cavitation_number(&self, gauge: f64, rho_l: f64) -> f64 {
        let u = self.reference_speed;
        (self.reference_pressure + gauge - self.vapour_pressure) / (0.5 * rho_l * u * u)
    }

    /// Move α through one step with the face fluxes `flux` of the last pressure solve (whose
    /// divergence is the volume source of [`Cavitation::rate`]): u·∇α, then the compensation
    /// taken out and the liquid that evaporated or condensed. Returns the face fluxes of α and
    /// the statistics, as [`alpha::advance`] does.
    pub fn alpha_step(
        &mut self,
        m: &FvMesh,
        alpha: &mut ScalarField,
        flux: &[f64],
        dt: f64,
        s: &AlphaSettings,
        ph: &Phases,
    ) -> (Vec<f64>, AlphaStats) {
        let (af, mut st, compensated) = alpha::advance_divergent(m, alpha, flux, dt, s);
        let vol = m.mesh.cell_volumes();
        let rl = ph.rho_water;
        let mut transferred = 0.0;
        for c in 0..alpha.cells.len() {
            let mdot = if self.rate[c].is_finite() {
                self.rate[c]
            } else {
                0.0
            };
            if mdot == 0.0 && compensated[c] == 0.0 {
                continue;
            }
            // the rest of the conservative update: the room the compensation gave the liquid,
            // and the liquid that evaporated (+) or condensed (−)
            let free = alpha.cells[c] - compensated[c] / vol[c] - mdot / rl * dt;
            let new = free.clamp(0.0, 1.0);
            alpha.cells[c] = new;
            transferred += mdot / rl * vol[c] * dt;
            self.clipped += (new - free) * vol[c];
        }
        self.transferred += transferred;
        self.last_transferred = transferred;
        st.min = alpha.cells.iter().cloned().fold(f64::INFINITY, f64::min);
        st.max = alpha
            .cells
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);
        st.volume = alpha.cells.iter().zip(vol).map(|(a, v)| a * v).sum();
        (af, st)
    }

    /// The linearised rate (s₀, a) of every cell at liquid fractions `alpha` and absolute
    /// pressures `p_abs` (see [`MassTransfer::linearise`]), with the rate limit of a step `dt`
    /// (see the module documentation).
    pub fn linearise(&self, alpha: &[f64], p_abs: &[f64], ph: &Phases, dt: f64) -> Vec<(f64, f64)> {
        let k = self.scales(ph);
        alpha
            .iter()
            .zip(p_abs)
            .map(|(&a, &p)| {
                let (s0, slope) = self.model.linearise(a, p, &k, self.min_pressure_difference);
                let f = rate_limit(s0 + slope * (k.vapour_pressure - p), a, dt, ph);
                (s0 * f, slope * f)
            })
            .collect()
    }

    /// Add the volume source (1/ρ_v − 1/ρ_l) V ṁ to a pressure equation for p_rgh written as
    /// Σ coef (p_P − p_N) = source (the form of [`crate::ops::laplacian`]) whose source holds
    /// −Σ F*: with p = p_rgh + `offset` (offset = p_ref + ρ g·x) and ṁ = s₀ + a (p_v − p), the
    /// implicit part goes on the diagonal.
    pub fn add_pressure_terms(
        &self,
        a: &mut LduMatrix,
        lin: &[(f64, f64)],
        offset: &[f64],
        vol: &[f64],
        ph: &Phases,
    ) {
        let k = 1.0 / ph.rho_air - 1.0 / ph.rho_water;
        for c in 0..a.diag.len() {
            let (s0, slope) = lin[c];
            if s0 == 0.0 && slope == 0.0 {
                continue;
            }
            a.diag[c] += k * vol[c] * slope;
            a.source[c] += k * vol[c] * (s0 + slope * (self.vapour_pressure - offset[c]));
        }
    }

    /// Keep the rates the face fluxes now carry: ṁ = s₀ + a (p_v − p) with the pressure of the
    /// last solve.
    pub fn set_rates(&mut self, lin: &[(f64, f64)], p_abs: &[f64]) {
        for (r, (&(s0, slope), &p)) in self.rate.iter_mut().zip(lin.iter().zip(p_abs)) {
            *r = s0 + slope * (self.vapour_pressure - p);
        }
    }

    /// Vapour volume Σ (1 − α) V, m³.
    pub fn vapour_volume(m: &FvMesh, alpha: &[f64]) -> f64 {
        alpha
            .iter()
            .zip(m.mesh.cell_volumes())
            .map(|(a, v)| (1.0 - a.clamp(0.0, 1.0)) * v)
            .sum()
    }
}

/// The factor 1 / (1 + Δt |ṁ| w / α_d) of the rate limit (see the module documentation) for a
/// rate `mdot` at liquid fraction `a` and a step `dt`: at most the share α_d that gives (liquid
/// for evaporation, vapour for condensation) changes in one step, |ṁ| f Δt w < α_d.
pub fn rate_limit(mdot: f64, a: f64, dt: f64, ph: &Phases) -> f64 {
    if mdot == 0.0 || !mdot.is_finite() {
        return 1.0;
    }
    let a = a.clamp(0.0, 1.0);
    let w = a / ph.rho_air + (1.0 - a) / ph.rho_water;
    let share = if mdot > 0.0 { a } else { 1.0 - a };
    if share <= 0.0 {
        return 0.0;
    }
    share / (share + dt.max(0.0) * mdot.abs() * w)
}

/// Vapour pressures of water (IAPWS, Wagner & Pruß 1993) and sea water (Nayar et al. 2016):
/// see [`fluidcraft_case::cavitation`].
pub use fluidcraft_case::cavitation::{sea_water_vapour_pressure, water_vapour_pressure};

/// The solver's mass-transfer model for the case's.
pub fn model_of(m: &fluidcraft_case::cavitation::CavitationModel) -> MassTransfer {
    use fluidcraft_case::cavitation::CavitationModel as C;
    match *m {
        C::SchnerrSauer {
            bubble_density,
            nucleus_radius,
        } => MassTransfer::SchnerrSauer {
            bubble_density,
            nucleus_radius,
        },
        C::Zwart {
            nucleation_fraction,
            bubble_radius,
            evaporation,
            condensation,
        } => MassTransfer::Zwart {
            nucleation_fraction,
            bubble_radius,
            evaporation,
            condensation,
        },
        C::Kunz {
            evaporation,
            condensation,
        } => MassTransfer::Kunz {
            evaporation,
            condensation,
        },
        C::Merkle {
            evaporation,
            condensation,
        } => MassTransfer::Merkle {
            evaporation,
            condensation,
        },
    }
}

/// The largest extent of the patches named in `surfaces` (the parts' surfaces), or of the
/// whole mesh when none of them is in it, m: the automatic reference length.
pub fn part_size(m: &FvMesh, surfaces: &[String]) -> f64 {
    let pts = m.mesh.points();
    let mut on_parts: Vec<usize> = m
        .mesh
        .patches()
        .iter()
        .filter(|p| surfaces.contains(&p.name))
        .flat_map(|p| p.faces().flat_map(|f| m.mesh.face(f).to_vec()))
        .collect();
    if on_parts.is_empty() {
        on_parts = (0..pts.len()).collect();
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for i in on_parts {
        for k in 0..3 {
            lo[k] = lo[k].min(pts[i][k]);
            hi[k] = hi[k].max(pts[i][k]);
        }
    }
    (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max)
}

/// Preflight of a cavitating run (part of [`super::help::check`]): an outlet must fix the
/// pressure level and carry away the liquid the vapour displaces, and must not itself be
/// below the vapour pressure.
pub fn preflight(s: &TwoPhase, physics: &str) -> Vec<Issue> {
    let Some(cav) = &s.cavitation else {
        return vec![];
    };
    let node = NodePath::from(format!("physics/{physics}/cavitation"));
    let mut out = vec![];
    if s.atmosphere.is_empty() {
        out.push(
            Issue::error(
                node.clone(),
                "A cavitating flow needs an outlet at a given pressure: vapour takes up room, and the liquid it displaces must leave somewhere.",
            )
            .rule("vof.cavitation.no_outlet")
            .hint("Make the downstream boundary an outlet (gauge pressure 0 is the reference pressure)."),
        );
    }
    let patches = s.m.mesh.patches();
    for &(k, p0, _) in &s.atmosphere {
        let p = cav.reference_pressure + p0;
        if p <= cav.vapour_pressure {
            out.push(
                Issue::error(
                    node.clone(),
                    format!(
                        "The outlet '{}' is at {p:.0} Pa absolute, not above the vapour pressure ({:.0} Pa): the liquid there boils.",
                        patches[k].name, cav.vapour_pressure
                    ),
                )
                .rule("vof.cavitation.outlet_boils")
                .hint("Raise the reference pressure or the outlet's gauge pressure."),
            );
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> Phases {
        Phases {
            rho_water: 998.2,
            rho_air: 0.0173,
            mu_water: 1.002e-3,
            mu_air: 9.73e-6,
        }
    }

    fn scales() -> TransferScales {
        let ph = water();
        Cavitation::new(
            MassTransfer::schnerr_sauer(),
            2339.0,
            101_325.0,
            10.0,
            0.1,
            1,
        )
        .scales(&ph)
    }

    fn all_models() -> [MassTransfer; 4] {
        [
            MassTransfer::schnerr_sauer(),
            MassTransfer::zwart(),
            MassTransfer::kunz(),
            MassTransfer::merkle(),
        ]
    }

    #[test]
    fn vapour_pressure_of_water_and_sea_water() {
        // IAPWS saturation pressures: 611.21 Pa at 0 °C, 2339.2 Pa at 20 °C, 101.418 kPa at 100 °C
        assert!((water_vapour_pressure(273.15) - 611.21).abs() < 0.05);
        assert!((water_vapour_pressure(293.15) - 2339.2).abs() < 0.5);
        assert!((water_vapour_pressure(373.15) - 101_418.0).abs() < 5.0);
        // sea water at 15 °C, 35 g/kg: about 1.8 % below fresh water
        let sw = sea_water_vapour_pressure(288.15, 35.0);
        assert!((sw - 1674.4).abs() < 1.0, "{sw}");
    }

    #[test]
    fn schnerr_sauer_evaporates_below_and_condenses_above_the_vapour_pressure() {
        let k = scales();
        let m = MassTransfer::schnerr_sauer();
        for a in [1.0, 0.99, 0.5, 0.1] {
            assert!(m.rate(a, 2339.0 - 1e4, &k) > 0.0, "evaporation at α = {a}");
        }
        for a in [0.99, 0.5, 0.1] {
            assert!(m.rate(a, 2339.0 + 1e4, &k) < 0.0, "condensation at α = {a}");
        }
        // nothing to condense in pure liquid, nothing to evaporate in pure vapour, nothing at p_v
        assert_eq!(m.rate(1.0, 2339.0 + 1e4, &k), 0.0);
        assert_eq!(m.rate(0.0, 2339.0 - 1e4, &k), 0.0);
        assert_eq!(m.rate(0.5, 2339.0, &k), 0.0);
        // magnitude at α_v = ½, 10 kPa below p_v, by hand: R_B = (3/(4π n₀))^{1/3},
        // ṁ = (ρ_v ρ_l / ρ) α_v α_l (3 / R_B) √(2/3 Δp / ρ_l)
        let (rl, rv) = (998.2, 0.0173);
        let rb = (3.0 / (4.0 * PI * 1e13)).cbrt();
        let rho = 0.5 * (rl + rv);
        let expect = rv * rl / rho * 0.25 * 3.0 / rb * (2.0 / 3.0 * 1e4 / rl).sqrt();
        let got = m.rate(0.5, 2339.0 - 1e4, &k);
        assert!((got - expect).abs() < 1e-9 * expect, "{got} vs {expect}");
        // and it grows as √|Δp|: four times the pressure difference, twice the rate
        let four = m.rate(0.5, 2339.0 - 4e4, &k);
        assert!((four / got - 2.0).abs() < 1e-12);
        // symmetric about p_v in this model
        assert!((m.rate(0.5, 2339.0 + 1e4, &k) + got).abs() < 1e-9 * got);
    }

    #[test]
    fn every_model_evaporates_below_and_condenses_above_the_vapour_pressure() {
        let k = scales();
        for m in all_models() {
            assert!(m.problem().is_none());
            assert!(m.rate(0.9, 0.0, &k) > 0.0, "{m:?} evaporates in a vacuum");
            assert!(m.rate(0.5, 2e5, &k) < 0.0, "{m:?} condenses at 2 bar");
            assert!(
                m.rate(0.0, 0.0, &k) <= 0.0,
                "{m:?}: no liquid, no evaporation"
            );
            assert!(
                m.rate(1.0, 2e5, &k) >= 0.0,
                "{m:?}: no vapour, no condensation"
            );
        }
    }

    #[test]
    fn zwart_kunz_and_merkle_follow_their_formulas() {
        let k = scales();
        let (rl, rv) = (998.2, 0.0173);
        let dp: f64 = 5000.0;
        // Zwart: 50 · 3 · 5e-4 · α_l ρ_v / 1e-6 · √(2/3 Δp/ρ_l)
        let z = MassTransfer::zwart().rate(0.8, 2339.0 - dp, &k);
        let ze = 50.0 * 3.0 * 5e-4 * 0.8 * rv / 1e-6 * (2.0 / 3.0 * dp / rl).sqrt();
        assert!((z - ze).abs() < 1e-9 * ze);
        let zc = MassTransfer::zwart().rate(0.8, 2339.0 + dp, &k);
        let zce = -0.01 * 3.0 * 0.2 * rv / 1e-6 * (2.0 / 3.0 * dp / rl).sqrt();
        assert!((zc - zce).abs() < 1e-9 * zce.abs());
        // Kunz: C_dest ρ_v α_l Δp / (½ ρ_l U² · L/U), C_prod ρ_v α_l² α_v / (L/U)
        let (q, t) = (0.5 * rl * 100.0, 0.1 / 10.0);
        let ku = MassTransfer::kunz().rate(0.8, 2339.0 - dp, &k);
        assert!((ku - 9e5 * rv * 0.8 * dp / (q * t)).abs() < 1e-9 * ku);
        let kc = MassTransfer::kunz().rate(0.8, 2339.0 + dp, &k);
        assert!((kc + 3e4 * rv * 0.64 * 0.2 / t).abs() < 1e-9 * kc.abs());
        // Merkle: linear in Δp on both sides
        let me = MassTransfer::merkle().rate(0.8, 2339.0 + dp, &k);
        assert!((me + 3e4 * rv * 0.2 * dp / (q * t)).abs() < 1e-9 * me.abs());
    }

    #[test]
    fn liquid_lost_equals_vapour_made_and_the_volume_source_matches() {
        // ṁ leaves the liquid (−ṁ/ρ_l of liquid volume per second) and enters the vapour
        // (+ṁ/ρ_v): the mixture volume grows by ṁ (1/ρ_v − 1/ρ_l), which is what the pressure
        // equation gets. Check it on the linearised form used there: at the linearisation point
        // the linear rate equals the model's, and the pressure term adds that volume.
        let k = scales();
        let ph = water();
        for m in all_models() {
            for (a, p) in [(0.9, 0.0), (0.5, 1000.0), (0.3, 3e4), (0.95, 2e5)] {
                let mdot = m.rate(a, p, &k);
                let (s0, slope) = m.linearise(a, p, &k, 1.0);
                assert!(slope >= 0.0);
                let lin = s0 + slope * (k.vapour_pressure - p);
                assert!(
                    (lin - mdot).abs() <= 1e-9 * mdot.abs().max(1e-12),
                    "{m:?} at α {a}, p {p}: {lin} vs {mdot}"
                );
                let liquid_mass = -mdot; // per m³ and second
                let vapour_mass = mdot;
                assert_eq!(liquid_mass + vapour_mass, 0.0);
                let volume = liquid_mass / ph.rho_water + vapour_mass / ph.rho_air;
                assert!(
                    (volume - mdot * (1.0 / ph.rho_air - 1.0 / ph.rho_water)).abs()
                        <= 1e-12 * volume.abs().max(1e-300)
                );
            }
        }
    }

    #[test]
    fn the_rate_limit_keeps_a_cell_from_giving_more_than_it_has() {
        // However fast the model and long the step, one step turns at most the liquid of a cell
        // into vapour, or its vapour into liquid; a small step takes the rate as it is.
        let ph = water();
        for model in all_models() {
            let cav = Cavitation::new(model, 2339.0, 0.0, 10.0, 0.1, 1);
            for a in [1.0, 0.999, 0.5, 0.01, 0.0] {
                for p in [-1e5, 0.0, 2000.0, 2400.0, 1e5, 1e7] {
                    for dt in [1e-9, 1e-6, 1e-3, 1.0] {
                        let (s0, slope) = cav.linearise(&[a], &[p], &ph, dt)[0];
                        let mdot = s0 + slope * (2339.0 - p);
                        let w = a / ph.rho_air + (1.0 - a) / ph.rho_water;
                        let share = if mdot > 0.0 { a } else { 1.0 - a };
                        assert!(slope >= 0.0);
                        assert!(
                            mdot.abs() * dt * w <= share * (1.0 + 1e-12),
                            "{model:?}: α {a}, p {p}, Δt {dt}: ṁ {mdot}"
                        );
                    }
                }
            }
        }
        let k = scales();
        let m = MassTransfer::schnerr_sauer();
        let raw = m.rate(0.9, 0.0, &k);
        let cav = Cavitation::new(m, 2339.0, 0.0, 10.0, 0.1, 1);
        let (_, slope) = cav.linearise(&[0.9], &[0.0], &ph, 1e-12)[0];
        assert!((slope * 2339.0 / raw - 1.0).abs() < 1e-6);
    }

    /// Three cells in a row, closed on the left and open on the right; the middle one turns
    /// liquid into vapour (or back) at rate `mdot` and the flux carries the volume it makes
    /// (or takes) through the open side. Returns α of the cells after one step, the liquid
    /// volume that left through the open side, and the cavitation state.
    fn row(alpha0: [f64; 3], mdot: f64, dt: f64) -> ([f64; 3], f64, f64, Cavitation) {
        use fluidcraft_mesh::block::BlockMesh;
        use fluidcraft_mesh::PatchKind;
        let mesh = BlockMesh::new_2d(3, 1, [0.0, 0.0], [3.0, 1.0], 1.0)
            .side(0, "w", PatchKind::Wall)
            .side(1, "open", PatchKind::Patch)
            .side(2, "w", PatchKind::Wall)
            .side(3, "w", PatchKind::Wall)
            .build()
            .unwrap();
        let m = FvMesh::new(mesh);
        let ph = water();
        let ni = m.n_internal();
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let cx: Vec<f64> = m.mesh.cell_centres().iter().map(|c| c[0]).collect();
        let order: Vec<usize> = {
            let mut o: Vec<usize> = (0..3).collect();
            o.sort_by(|&a, &b| cx[a].total_cmp(&cx[b]));
            o
        };
        let (mid, right) = (order[1], order[2]);
        // the volume the middle cell makes per second goes out through the right cell
        let d = mdot * (1.0 / ph.rho_air - 1.0 / ph.rho_water) * m.mesh.cell_volumes()[mid];
        let mut flux = vec![0.0; m.mesh.n_faces()];
        for f in 0..ni {
            if own[f] == mid && nb[f] == right {
                flux[f] = d;
            } else if own[f] == right && nb[f] == mid {
                flux[f] = -d;
            }
        }
        let open = m.mesh.patch("open").unwrap().faces();
        for f in open {
            flux[f] = d;
        }
        let mut alpha = ScalarField::uniform(&m, "alpha", 0.0, crate::field::Bc::ZeroGradient);
        for (i, &c) in order.iter().enumerate() {
            alpha.cells[c] = alpha0[i];
        }
        alpha.update_boundary(&m, None);
        let before: f64 = alpha
            .cells
            .iter()
            .zip(m.mesh.cell_volumes())
            .map(|(a, v)| a * v)
            .sum();
        let mut cav = Cavitation::new(MassTransfer::schnerr_sauer(), 2339.0, 0.0, 1.0, 1.0, 3);
        cav.rate[mid] = mdot;
        let (_, st) = cav.alpha_step(&m, &mut alpha, &flux, dt, &AlphaSettings::default(), &ph);
        let after: f64 = alpha
            .cells
            .iter()
            .zip(m.mesh.cell_volumes())
            .map(|(a, v)| a * v)
            .sum();
        let out = [alpha.cells[order[0]], alpha.cells[mid], alpha.cells[right]];
        (out, before - after, st.boundary_outflow, cav)
    }

    #[test]
    fn the_alpha_step_keeps_the_liquid_and_makes_room_for_the_vapour() {
        let ph = water();
        // evaporation in liquid: the middle cell's vapour fraction grows by ṁ Δt / ρ_v
        let (mdot, dt) = (0.01, 0.1);
        let (a, lost, outflow, cav) = row([1.0, 1.0, 1.0], mdot, dt);
        assert_eq!(a[0], 1.0);
        assert!(
            (a[1] - (1.0 - mdot * dt / ph.rho_air)).abs() < 1e-12,
            "{a:?}"
        );
        assert!(a.iter().all(|x| (0.0..=1.0).contains(x)));
        // the liquid the cells lost flowed out or evaporated (to round-off)
        assert!(
            (lost - outflow - cav.last_transferred).abs() < 1e-14,
            "{lost} vs {outflow} + {}",
            cav.last_transferred
        );
        assert!((cav.last_transferred - mdot / ph.rho_water * dt).abs() < 1e-18);
        assert_eq!(cav.clipped, 0.0);
        // condensation of a half-full cell: liquid comes in from the open side
        let (a, lost, outflow, cav) = row([1.0, 0.5, 1.0], -0.004, 0.1);
        assert!(a[1] > 0.5 && a[1] <= 1.0, "{a:?}");
        assert!((lost - outflow - cav.last_transferred).abs() < 1e-14);
        // a rate far beyond what the cell holds is clipped, and the clipping is booked
        let (a, lost, outflow, cav) = row([1.0, 1.0, 1.0], 1.0, 0.1);
        assert_eq!(a[1], 0.0);
        assert!(cav.clipped > 0.0);
        assert!((lost - outflow - cav.last_transferred + cav.clipped).abs() < 1e-12);
    }
}
