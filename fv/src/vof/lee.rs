// SPDX-License-Identifier: AGPL-3.0-or-later
//! Evaporation and condensation at the free surface: the Lee model.
//!
//! The two phases of [`super::inter::TwoPhase`] are a liquid (α = 1) and its own vapour
//! (α = 0), one temperature for both ([`super::heat`]). Where the mixture is hotter than the
//! saturation temperature T_sat, liquid evaporates; where it is colder, vapour condenses
//! (W. H. Lee, *A pressure iteration scheme for two-phase flow modeling*, in T. N. Veziroglu
//! (ed.), *Multiphase Transport: Fundamentals, Reactor Safety, Applications*, Hemisphere,
//! Washington DC, 1980, pp. 407–431):
//!
//! ```text
//! ṁ = r_e α ρ_l (T − T_sat)/T_sat          where T > T_sat (evaporation),
//! ṁ = r_c (1 − α) ρ_v (T − T_sat)/T_sat    where T < T_sat (condensation, ṁ < 0),
//! ```
//!
//! in kg/(m³ s), positive where liquid evaporates. The coefficients r_e and r_c (1/s, the
//! "evaporation and condensation frequencies") are numerical relaxation rates rather than
//! properties: the larger they are, the closer the free surface stays to T_sat. Published
//! studies used values from 0.1 to 10⁷ 1/s, and the right one depends on the mesh, the time
//! step and the flow (C. R. Kharangate & I. Mudawar, *Review of computational studies on
//! boiling and condensation*, Int. J. Heat Mass Transfer 108 (2017) 1164–1196, §4.2.3; S. C. K.
//! De Schepper, G. J. Heynderickx & G. B. Marin, *Modeling the evaporation of a hydrocarbon
//! feedstock in the convection section of a steam cracker*, Comput. Chem. Eng. 33 (2009)
//! 122–132, used the Lee model's default 0.1 1/s on a coarse industrial mesh). With heat
//! reaching the surface by conduction through a cell of size Δx, the surface sits about
//! ΔT_i ≈ q T_sat/(r ρ_l L Δx) above T_sat for a heat flux q, so a run should check that its
//! surface superheat is small against the superheats that drive it: the run notes report it.
//!
//! The mass transfer enters three equations, conserving mass and energy:
//!
//! * the α equation, ∂α/∂t + ∇·(α u) = −ṁ/ρ_l ([`Lee::alpha_step`], as for cavitation: u·∇α
//!   bounded, then the compensation α ∇·u and the liquid that evaporated taken out, so the
//!   liquid is conserved exactly);
//! * the pressure equation, ∇·u = ṁ (1/ρ_v − 1/ρ_l): a kilogram of water that boils at 1 atm
//!   takes 1600 times the room it had ([`Lee::add_pressure_source`]);
//! * the energy equation, −ṁ L of the mass each α step actually turned into vapour (or back),
//!   so the energy E = Σ (C θ + (1 − α) ρ_v L) V of [`super::heat`] is conserved exactly.
//!
//! Each time step the α step uses the rates of the last pressure solve (the rates its fluxes
//! carry); the energy equation then takes the latent heat of the rates of the next step
//! implicitly, ṁ = K (T − T_sat) with the slope K = r_e α ρ_l/T_sat or r_c (1 − α) ρ_v/T_sat of
//! the branch the cell's new temperature is on (a few passes settle the branch), so heat that
//! reaches the surface in a step is spent there however long the step (with the rates of the
//! step before, heat would cross the surface cell within a long step and boil the liquid
//! ahead of it); and the rates of that solve go to the pressure equation and the next α step.
//! The mass a cell is to convert is "pending" between the two (its latent heat is taken, its
//! vapour not yet made) and E counts it; the next α step converts it, less what the step
//! limit holds back (a cell cannot give more liquid, or vapour, than it holds), and that
//! difference, with that of a changed time step, goes back into the next energy solve
//! explicitly. However large r, the temperature stays between T_sat and its neighbours' (the
//! implicit sink keeps the matrix an M-matrix), and the coupling is stable at any time step.
//!
//! The saturation temperature can follow the local absolute pressure p = p_ref + p_gauge:
//! constant (the default), the Clausius–Clapeyron relation through T_sat at p_ref,
//! 1/T_sat = 1/T_ref − (R_v/L) ln(p/p_ref) (ideal-gas vapour, liquid volume neglected, constant
//! L: e.g. Y. A. Çengel & M. A. Boles, *Thermodynamics*, ch. 12), or a table of (p, T_sat)
//! interpolated in ln p.

use super::alpha::{self, AlphaSettings, AlphaStats};
use super::inter::Phases;
use crate::field::ScalarField;
use crate::matrix::LduMatrix;
use crate::FvMesh;

/// How the saturation temperature follows the absolute pressure.
#[derive(Clone, Debug, PartialEq)]
pub enum Saturation {
    /// The same everywhere, K.
    Constant(f64),
    /// Clausius–Clapeyron through T_sat = `t_ref` (K) at `p_ref` (Pa, absolute), with the
    /// vapour's gas constant R/M (J/(kg K)) and latent heat (J/kg).
    ClausiusClapeyron { t_ref: f64, p_ref: f64, gas_constant: f64, latent_heat: f64 },
    /// (ln p, T_sat) points in increasing pressure, interpolated linearly in ln p and held
    /// at the ends.
    Table(Vec<(f64, f64)>),
}

impl Saturation {
    /// T_sat at absolute pressure `p` (Pa), K.
    pub fn temperature(&self, p: f64) -> f64 {
        match self {
            Saturation::Constant(t) => *t,
            Saturation::ClausiusClapeyron { t_ref, p_ref, gas_constant, latent_heat } => {
                let p = p.max(1e-3 * p_ref);
                1.0 / (1.0 / t_ref - gas_constant / latent_heat * (p / p_ref).ln())
            }
            Saturation::Table(pts) => {
                let lp = p.max(1e-300).ln();
                match pts.iter().position(|(l, _)| *l >= lp) {
                    None => pts.last().map_or(f64::NAN, |x| x.1),
                    Some(0) => pts[0].1,
                    Some(i) => {
                        let (l0, t0) = pts[i - 1];
                        let (l1, t1) = pts[i];
                        t0 + (t1 - t0) * (lp - l0) / (l1 - l0)
                    }
                }
            }
        }
    }

    pub fn is_constant(&self) -> bool {
        matches!(self, Saturation::Constant(_))
    }
}

/// The Lee rate ṁ (kg/(m³ s), + where liquid evaporates) at liquid fraction `a` and
/// temperature `t` (K), with saturation temperature `t_sat`, densities `rho_l`, `rho_v` and
/// coefficients `r_e`, `r_c` (1/s). See the module documentation.
pub fn lee_rate(a: f64, t: f64, t_sat: f64, rho_l: f64, rho_v: f64, r_e: f64, r_c: f64) -> f64 {
    let a = a.clamp(0.0, 1.0);
    let x = (t - t_sat) / t_sat;
    if x > 0.0 {
        r_e * a * rho_l * x
    } else if x < 0.0 {
        r_c * (1.0 - a) * rho_v * x
    } else {
        0.0
    }
}

/// The share (0 to 1) of a rate `mdot` (kg/(m³ s)) that one α step of `dt` can convert at
/// liquid fraction `a`: the step takes |ṁ| Δt (α/ρ_v + (1 − α)/ρ_l) from the fraction of the
/// phase that gives (α evaporating, 1 − α condensing; the u·∇α form of the α equation), and
/// there is no more of it than that fraction. Unlike the smooth limit of cavitation this one
/// does not touch a rate the cell can afford, so a surface cell keeps evaporating at the rate
/// its heat drives until its liquid is gone.
pub fn step_limit(mdot: f64, a: f64, dt: f64, ph: &Phases) -> f64 {
    if mdot == 0.0 || !mdot.is_finite() {
        return 1.0;
    }
    let a = a.clamp(0.0, 1.0);
    let share = if mdot > 0.0 { a } else { 1.0 - a };
    let take = dt.max(0.0) * mdot.abs() * (a / ph.rho_air + (1.0 - a) / ph.rho_water);
    if take <= share {
        1.0
    } else {
        share / take
    }
}

/// Take back the liquid a cell gave its neighbours in an α step but did not have. A surface
/// cell that evaporates pushes liquid out through its faces (the compressive face values take
/// it from the liquid side) and loses the liquid that evaporated as well; in the step it runs
/// dry, that can come to more than it held, and `free` (α after the step, before it is kept
/// inside [0, 1]) drops below 0. The missing volume then comes off the α fluxes `af` (m³/s of
/// liquid, + out of the owner) of the internal faces its liquid left through, in proportion,
/// and so out of the neighbours that received it, which hold liquid to spare; a cell above 1
/// (condensing) gives its surplus back through the faces liquid came in by. Liquid and the α
/// fluxes stay consistent (the energy and momentum equations build their fluxes from `af`),
/// and only what no face can give back is left to clipping.
fn rebalance(m: &FvMesh, free: &mut [f64], af: &mut [f64], dt: f64) {
    if dt <= 0.0 {
        return;
    }
    let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
    let vol = m.mesh.cell_volumes();
    let ni = m.n_internal();
    for c in 0..free.len() {
        let short = free[c] < 0.0;
        if !short && free[c] <= 1.0 {
            continue;
        }
        let need = if short { -free[c] } else { free[c] - 1.0 } * vol[c];
        // liquid volume over the step out of c (short) or into c (surplus) through face f
        let moved = |f: usize, af: &[f64]| {
            let out = if own[f] == c { af[f] } else { -af[f] } * dt;
            if short {
                out
            } else {
                -out
            }
        };
        let total: f64 = m.mesh.cell_faces(c).iter().filter(|&&f| f < ni).map(|&f| moved(f, af).max(0.0)).sum();
        if total <= 0.0 {
            continue;
        }
        let take = need.min(total);
        for &f in m.mesh.cell_faces(c) {
            if f >= ni {
                continue;
            }
            let v = moved(f, af);
            if v <= 0.0 {
                continue;
            }
            let share = take * v / total;
            let (sign, other) = if own[f] == c { (1.0, nb[f]) } else { (-1.0, own[f]) };
            if short {
                // less liquid left through f: the cell that took it has that much less
                af[f] -= sign * share / dt;
                free[other] -= share / vol[other];
            } else {
                // less liquid came in through f: the cell that gave it keeps it
                af[f] += sign * share / dt;
                free[other] += share / vol[other];
            }
        }
        free[c] += if short { take } else { -take } / vol[c];
    }
}

/// The state to redo a step or continue a run.
#[derive(Clone, Debug)]
pub struct LeeState {
    pub rate: Vec<f64>,
    pub pending: Vec<f64>,
    pub evaporated: f64,
    pub condensed: f64,
    pub transferred: f64,
    pub clipped: f64,
    pub vapour_outflow: f64,
}

/// Evaporation and condensation at the free surface. See the module documentation.
#[derive(Clone, Debug)]
pub struct Lee {
    pub saturation: Saturation,
    /// Absolute pressure at gauge pressure 0, Pa ("Operating pressure"): the pressure of
    /// [`Lee::saturation`] is this plus the run's pressure.
    pub reference_pressure: f64,
    /// Saturation temperature at the reference pressure, K: the reference of the stored heat.
    pub t_sat: f64,
    /// Latent heat of vaporisation at `t_sat`, J/kg.
    pub latent_heat: f64,
    /// Evaporation and condensation coefficients r_e and r_c, 1/s.
    pub evaporation: f64,
    pub condensation: f64,
    /// ṁ of every cell (kg/(m³ s), + where liquid evaporates): the rates the face fluxes of the
    /// last pressure solve carry and the next α step uses.
    pub rate: Vec<f64>,
    /// Mass whose latent heat the last energy solve took, for the next α step to convert, kg
    /// per cell (+ evaporating): Σ L · pending is part of the energy E of [`super::heat`].
    pub pending: Vec<f64>,
    /// Mass the last α step turned into vapour (+) or back into liquid (−) in each cell, kg.
    pub converted: Vec<f64>,
    /// Mass evaporated and condensed since the start, kg (both ≥ 0).
    pub evaporated: f64,
    pub condensed: f64,
    /// Liquid volume turned into vapour (+) or back (−) since the start, and by the last α
    /// step, m³.
    pub transferred: f64,
    pub last_transferred: f64,
    /// Liquid volume that keeping α inside [0, 1] added (+) or removed (−) since the start, m³.
    pub clipped: f64,
    /// Vapour mass that left through the boundaries since the start, kg (in: −).
    pub vapour_outflow: f64,
    /// Largest |T − T_sat| in cells the surface cuts (0.01 < α < 0.99) after the last energy
    /// solve, K.
    pub interface_superheat: f64,
    /// Where the coefficients came from, for the run notes (None: as given).
    pub note: Option<String>,
}

impl Lee {
    /// The Lee model with saturation `saturation` (T_sat `t_sat` K at absolute pressure
    /// `reference_pressure` Pa), latent heat `latent_heat` J/kg and coefficients `r_e`, `r_c`
    /// 1/s, for a mesh of `cells` cells.
    pub fn new(saturation: Saturation, reference_pressure: f64, latent_heat: f64, r_e: f64, r_c: f64, cells: usize) -> Result<Lee, String> {
        let t_sat = saturation.temperature(reference_pressure);
        if !(t_sat.is_finite() && t_sat > 0.0) {
            return Err(format!("the saturation temperature at {reference_pressure} Pa is not a temperature above 0 K"));
        }
        if !(latent_heat.is_finite() && latent_heat > 0.0) {
            return Err("the latent heat must be above 0 J/kg".into());
        }
        if !(r_e.is_finite() && r_e >= 0.0 && r_c.is_finite() && r_c >= 0.0) {
            return Err("the evaporation and condensation coefficients must be 0 or more (1/s)".into());
        }
        Ok(Lee {
            saturation,
            reference_pressure,
            t_sat,
            latent_heat,
            evaporation: r_e,
            condensation: r_c,
            rate: vec![0.0; cells],
            pending: vec![0.0; cells],
            converted: vec![0.0; cells],
            evaporated: 0.0,
            condensed: 0.0,
            transferred: 0.0,
            last_transferred: 0.0,
            clipped: 0.0,
            vapour_outflow: 0.0,
            interface_superheat: 0.0,
            note: None,
        })
    }

    /// Move α through one step with the face fluxes `flux` of the last pressure solve (whose
    /// divergence is the volume source of [`Lee::rate`]): u·∇α, then the compensation taken out
    /// and the liquid that evaporated or condensed (as [`super::cavitation::Cavitation::alpha_step`]).
    /// Returns the α face fluxes and statistics as [`alpha::advance`] does, and keeps the mass
    /// each cell converted in [`Lee::converted`].
    pub fn alpha_step(&mut self, m: &FvMesh, alpha: &mut ScalarField, flux: &[f64], dt: f64, s: &AlphaSettings, ph: &Phases) -> (Vec<f64>, AlphaStats) {
        let (mut af, mut st, compensated) = alpha::advance_divergent(m, alpha, flux, dt, s);
        let vol = m.mesh.cell_volumes();
        let rl = ph.rho_water;
        let mut transferred = 0.0;
        // α after the step, before it is kept inside [0, 1]
        let mut free = alpha.cells.clone();
        for c in 0..alpha.cells.len() {
            let mdot = if self.rate[c].is_finite() { self.rate[c] } else { 0.0 };
            self.converted[c] = mdot * vol[c] * dt;
            if mdot > 0.0 {
                self.evaporated += self.converted[c];
            } else {
                self.condensed -= self.converted[c];
            }
            if mdot == 0.0 && compensated[c] == 0.0 {
                continue;
            }
            free[c] = alpha.cells[c] - compensated[c] / vol[c] - mdot / rl * dt;
            transferred += mdot / rl * vol[c] * dt;
        }
        rebalance(m, &mut free, &mut af, dt);
        for c in 0..alpha.cells.len() {
            let new = free[c].clamp(0.0, 1.0);
            alpha.cells[c] = new;
            self.clipped += (new - free[c]) * vol[c];
        }
        self.transferred += transferred;
        self.last_transferred = transferred;
        st.min = alpha.cells.iter().cloned().fold(f64::INFINITY, f64::min);
        st.max = alpha.cells.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        st.volume = alpha.cells.iter().zip(vol).map(|(a, v)| a * v).sum();
        (af, st)
    }

    /// T_sat of every one of `n` cells, K: the constant one, or at each cell's absolute
    /// pressure `p_abs` (Pa) when the saturation temperature follows the pressure.
    pub fn saturation_temperatures(&self, n: usize, p_abs: Option<&[f64]>) -> Vec<f64> {
        match p_abs {
            Some(p) if !self.saturation.is_constant() => p.iter().map(|&p| self.saturation.temperature(p)).collect(),
            _ => vec![self.t_sat; n],
        }
    }

    /// dṁ/dT of the Lee rate on one branch, kg/(m³ s K): r_e α ρ_l/T_sat evaporating,
    /// r_c (1 − α) ρ_v/T_sat condensing, at liquid fraction `a`.
    pub fn slope(&self, a: f64, t_sat: f64, evaporating: bool, rho_l: f64, rho_v: f64) -> f64 {
        let a = a.clamp(0.0, 1.0);
        if evaporating {
            self.evaporation * a * rho_l / t_sat
        } else {
            self.condensation * (1.0 - a) * rho_v / t_sat
        }
    }

    /// Take the rates `raw` (kg/(m³ s)) whose latent heat the energy solve of a step `dt` just
    /// took: they are pending until the next α step, which converts them less what
    /// [`step_limit`] holds back. `t` and `t_sat` (K) after the solve give the surface's
    /// distance from saturation for the run notes.
    #[allow(clippy::too_many_arguments)]
    pub fn set_rates(&mut self, alpha: &[f64], raw: &[f64], t: &[f64], t_sat: &[f64], vol: &[f64], dt: f64, ph: &Phases) {
        let mut superheat: f64 = 0.0;
        for c in 0..alpha.len() {
            let a = alpha[c].clamp(0.0, 1.0);
            if a > 0.01 && a < 0.99 {
                superheat = superheat.max((t[c] - t_sat[c]).abs());
            }
            let mdot = if raw[c].is_finite() { raw[c] } else { 0.0 };
            self.pending[c] = mdot * vol[c] * dt;
            self.rate[c] = mdot * step_limit(mdot, a, dt, ph);
        }
        self.interface_superheat = superheat;
    }

    /// Add the volume source (1/ρ_v − 1/ρ_l) V ṁ of the rates to a pressure equation written as
    /// [`super::cavitation::Cavitation::add_pressure_terms`] takes it (source = −Σ F* + V ∇·u).
    pub fn add_pressure_source(&self, a: &mut LduMatrix, vol: &[f64], ph: &Phases) {
        let k = 1.0 / ph.rho_air - 1.0 / ph.rho_water;
        for c in 0..a.diag.len() {
            if self.rate[c] != 0.0 {
                a.source[c] += k * vol[c] * self.rate[c];
            }
        }
    }

    /// Vapour mass made per second now, kg/s (condensing: −): Σ ṁ V.
    pub fn net_rate(&self, m: &FvMesh) -> f64 {
        self.rate.iter().zip(m.mesh.cell_volumes()).map(|(r, v)| r * v).sum()
    }

    pub fn state(&self) -> LeeState {
        LeeState {
            rate: self.rate.clone(),
            pending: self.pending.clone(),
            evaporated: self.evaporated,
            condensed: self.condensed,
            transferred: self.transferred,
            clipped: self.clipped,
            vapour_outflow: self.vapour_outflow,
        }
    }

    pub fn set_state(&mut self, s: &LeeState) {
        if s.rate.len() == self.rate.len() {
            self.rate.clone_from(&s.rate);
        }
        if s.pending.len() == self.pending.len() {
            self.pending.clone_from(&s.pending);
        }
        self.evaporated = s.evaporated;
        self.condensed = s.condensed;
        self.transferred = s.transferred;
        self.clipped = s.clipped;
        self.vapour_outflow = s.vapour_outflow;
    }

    /// Lines for the run notes.
    pub fn report(&self) -> Vec<String> {
        let law = match &self.saturation {
            Saturation::Constant(_) => "constant".to_string(),
            Saturation::ClausiusClapeyron { gas_constant, .. } => format!("following the pressure (Clausius–Clapeyron, R = {gas_constant:.2} J/(kg K))"),
            Saturation::Table(p) => format!("following the pressure (table of {} points)", p.len()),
        };
        vec![
            format!(
                "evaporation and condensation (Lee): saturation temperature {:.2} K at {:.0} Pa ({law}), latent heat {:.4e} J/kg, coefficients {:.4e} 1/s (evaporation) and {:.4e} 1/s (condensation){}",
                self.t_sat,
                self.reference_pressure,
                self.latent_heat,
                self.evaporation,
                self.condensation,
                self.note.as_ref().map_or(String::new(), |n| format!(", {n}"))
            ),
            format!(
                "evaporation and condensation (Lee): {:.4e} kg evaporated and {:.4e} kg condensed since the start (net {:.4e} kg); surface within {:.3} K of saturation; α clipping {:.2e} m³ of liquid",
                self.evaporated,
                self.condensed,
                self.evaporated - self.condensed,
                self.interface_superheat,
                self.clipped
            ),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_rate_evaporates_above_and_condenses_below_saturation() {
        let (rl, rv) = (958.35, 0.5976);
        assert!(lee_rate(1.0, 383.12, 373.12, rl, rv, 100.0, 100.0) > 0.0);
        assert_eq!(lee_rate(0.0, 383.12, 373.12, rl, rv, 100.0, 100.0), 0.0, "no liquid, nothing evaporates");
        assert!(lee_rate(0.0, 363.12, 373.12, rl, rv, 100.0, 100.0) < 0.0);
        assert_eq!(lee_rate(1.0, 363.12, 373.12, rl, rv, 100.0, 100.0), 0.0, "no vapour, nothing condenses");
        let r = lee_rate(0.5, 383.12, 373.12, rl, rv, 100.0, 0.0);
        assert!((r - 100.0 * 0.5 * rl * 10.0 / 373.12).abs() < 1e-9);
    }

    #[test]
    fn saturation_follows_the_pressure() {
        let cc = Saturation::ClausiusClapeyron { t_ref: 373.124, p_ref: 101_325.0, gas_constant: 461.52, latent_heat: 2.2564e6 };
        assert!((cc.temperature(101_325.0) - 373.124).abs() < 1e-9);
        // two atmospheres: IAPWS gives 393.4 K (120.2 °C at 2 bar, 0.6 K more at 2.03 bar);
        // Clausius–Clapeyron with a constant latent heat is within a kelvin
        let t2 = cc.temperature(2.0 * 101_325.0);
        assert!((t2 - 394.0).abs() < 1.0, "{t2}");
        let table = Saturation::Table(vec![((50_000.0f64).ln(), 354.5), ((101_325.0f64).ln(), 373.12), ((200_000.0f64).ln(), 393.4)]);
        assert!((table.temperature(101_325.0) - 373.12).abs() < 1e-9);
        assert_eq!(table.temperature(1.0), 354.5);
        assert_eq!(table.temperature(1e9), 393.4);
        let mid = table.temperature(150_000.0);
        assert!(mid > 373.12 && mid < 393.4);
    }

    #[test]
    fn the_step_limit_takes_no_more_than_the_cell_holds_and_leaves_affordable_rates_alone() {
        let ph = Phases { rho_water: 958.35, rho_air: 0.5976, mu_water: 2.8e-4, mu_air: 1.2e-5 };
        let dt = 1e-2;
        assert_eq!(step_limit(1.0, 0.5, dt, &ph), 1.0);
        for (mdot, a) in [(1e3, 0.01), (1e5, 0.5), (-1e3, 0.99), (-1e6, 0.2)] {
            let k = step_limit(mdot, a, dt, &ph);
            let take = dt * (mdot * k).abs() * (a / ph.rho_air + (1.0 - a) / ph.rho_water);
            let share = if mdot > 0.0 { a } else { 1.0 - a };
            assert!(k > 0.0 && k < 1.0 && (take - share).abs() < 1e-12, "{mdot} at {a}: {take} vs {share}");
        }
        assert_eq!(step_limit(1.0, 0.0, dt, &ph), 0.0, "nothing to evaporate");
        assert_eq!(step_limit(-1.0, 1.0, dt, &ph), 0.0, "nothing to condense");
    }
}
