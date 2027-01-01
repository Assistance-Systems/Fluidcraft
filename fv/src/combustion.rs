// SPDX-License-Identifier: AGPL-3.0-or-later
//! Reacting flow in the finite-volume solver: what [`crate::solver::FvSolver`] builds from the
//! reactions of a physics' gas mixture ([`fluidcraft_case::combustion`]). The mixture's gases
//! are transported by [`crate::species`]; this module gives them and the temperature their
//! sources, once before every outer iteration from the latest state (steady runs), or reacts
//! them after each time step's transport (transient runs).
//!
//! * Rates, steady runs: every cell's reactions are solved together with the cell's own
//!   transport, the cell taken as a perfectly stirred reactor ([`Kinetics::stirred`],
//!   point-implicit chemistry): the gas that transport alone would give (the latest state less
//!   the reaction sources it took up) reacts against the cell's own coefficient in its transport
//!   equations, at its temperature, density and composition (and k and ε for eddy dissipation,
//!   [`fluidcraft_case::combustion::kinetics`]). The rates at the state that gives are the
//!   sources. Chemistry much faster than the flow is then as stable as slow chemistry, no gas is
//!   consumed beyond what is there, and a converged run has the rates of its own state exactly.
//! * Rates, transient runs: the reactions act after each time step's transport (operator
//!   splitting, Lie's first-order sequence): every cell reacts over the step as a closed reactor
//!   at constant pressure and enthalpy, by backward Euler ([`Kinetics::stirred`] with a = ρ/Δt),
//!   so the elements and the enthalpy are exactly what the transport left, however far the
//!   step's outer iterations are from converging a cell that the flame crosses and whose
//!   density changes several-fold within the step. The next step's continuity takes up the
//!   expansion. In either kind of run the gas inside an active ignition zone is held at the
//!   zone's temperature and burns at its finite rate, whatever the rate model.
//! * Species (steady runs): what a reaction makes is an explicit source; what it uses is an
//!   implicit one, proportional to the gas's own fraction about the solved state (Patankar
//!   1980, §7.2), so no gas is consumed below zero; the fractions stay within [0, 1].
//! * Time: the gases, the temperature and the density's rate in the continuity equation step
//!   with backward Euler (first order, as the chemistry's splitting is): BDF2 extrapolates
//!   from the last two steps, and after a flame crossed a cell within a step it would carry
//!   the fractions out of [0, 1] and draw burnt gas back in. A step ends with the density the
//!   gases' last solve conserved mass with (`VariableDensity::conserve_steps`), so the
//!   chemistry starts from the masses the transport left.
//! * Energy: the solver's temperature equation is the energy equation per unit ρ_ref c_p,ref.
//!   A flame's gas has another specific heat (air 1.0 kJ/(kg·K), burnt gas 1.4), so the
//!   equation solved is that of the mixture's sensible enthalpy h_s(T, Y) = Σ Y_k h_s,k(T) with
//!   the heat release −Σ h°_f,k ω_k as its source: written as the temperature equation plus
//!   the transport (time, convection and turbulent diffusion) of Δ = h_s/c_p,ref − (T − T°),
//!   which is zero where c_p = c_p,ref. That term is a deferred correction from the latest
//!   state, with its diagonal times (c_p/c_p,ref − 1) on both sides of the equation to keep the
//!   iterations stable; at convergence the energy balance is the enthalpy's, exactly.
//!   Conduction stays λ ∇T with the solver's conductivity.
//! * Temperature limits: the temperature is kept within the reactions' limits, and the run
//!   notes how many cells had to be.
//! * Fields: heat release rate (W/m³), the rate of every reaction (mol/(m³·s)), Bilger's
//!   mixture fraction (between the fuel and the surroundings) and the equivalence ratio of the
//!   elements; the gases' mass and mole fractions come with the mixture.
//! * Notes: the heat released, the fuel burned against the fuel that comes in (how far from
//!   complete burning the run is), the hottest gas, and the cells held at a temperature limit.

// Solver errors carry a location and a hint for the user; they are rare, so size does not matter.
#![allow(clippy::result_large_err)]

use crate::field::ScalarField;
use crate::ops::{self, Convection, TimeScheme};
use crate::scalar::LinearSource;
use crate::simple::Simple;
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::combustion::kinetics::{Eddies, Kinetics};
use fluidcraft_case::combustion::{self as cc, thermo, Ignition, RateModel};
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::gas::R_UNIVERSAL;
use fluidcraft_case::setup::{Boundary, Continuum, Material, Time};
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::NodePath;

/// How hard an ignition zone holds its temperature: the implicit source's rate, 1/s.
const HOLD_RATE: f64 = 1e7;

/// The reactions of a run.
#[derive(Clone, Debug)]
pub struct ReactionRun {
    kin: Kinetics,
    mechanism: String,
    /// The scalar of every gas of the mixture but the carrier, in the mixture's order.
    gases: Vec<usize>,
    temperature: usize,
    rho_ref: f64,
    /// The specific heat of the temperature equation, J/(kg·K).
    c_ref: f64,
    limits: [f64; 2],
    zones: Vec<(Ignition, Vec<usize>)>,
    transient: bool,
    /// Bilger's β of the fuel and of the surroundings, for the mixture fraction.
    beta: [f64; 2],
    /// The rate of every reaction in every cell, mol/(m³·s), from the latest update.
    rates: Vec<Vec<f64>>,
    /// Heat release rate in every cell, W/m³.
    heat: Vec<f64>,
    /// Cells held at the lower and the upper temperature limit after the last iteration.
    clipped: [usize; 2],
    /// The most cells held at a limit in any iteration.
    clipped_most: usize,
    /// Heat released and fuel burned so far, J and kg (transient runs).
    released: f64,
    burned: f64,
    /// Every reaction's extent in every cell from the latest update, mol/kg: where the next
    /// update's cell solve starts.
    xi: Vec<Vec<f64>>,
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// Build the reactions of physics `phys` into `flow`, after its temperature and gases
/// ([`crate::species::build`]); None when the mixture has no reactions.
pub fn build(flow: &mut Simple, phys: &Continuum, mat: &Material, _boundaries: &[(String, Boundary)], pnode: &str) -> Result<Option<ReactionRun>, SolverError> {
    let Some(sp) = phys.species.as_ref() else { return Ok(None) };
    let Some(r) = sp.reactions.as_ref() else { return Ok(None) };
    let rnode = format!("{pnode}/species/reactions");
    let mut r = r.clone();
    r.rate.refresh(cc::Reactions::auto_rate(phys.turbulence));
    let kin = Kinetics::new(&r, sp).map_err(|e| err(e, &rnode, "fix the reactions or the gases of the mixture"))?;
    let temperature = flow.scalar_index("T").ok_or_else(|| err("reactions release heat: switch the energy equation on", &rnode, "switch heat on in the physics"))?;
    let gases: Vec<usize> = sp
        .components
        .iter()
        .map(|c| flow.scalar_index(&format!("{} mass fraction", c.label())).ok_or_else(|| err(format!("gas {} is not transported", c.label()), &rnode, "check the mixture")))
        .collect::<Result<_, _>>()?;
    let th = mat.thermal.ok_or_else(|| err("the gas has no heat properties", &rnode, "give the material its specific heat"))?;
    if r.rate.value.uses_turbulence() && flow.turbulence.as_ref().is_none_or(|t| t.k().is_none()) {
        return Err(err("eddy dissipation needs the k and ε of a two-equation turbulence model", &rnode, "use the finite rate, or a k-ε or k-ω model"));
    }
    let mut zones = vec![];
    for z in &r.ignition {
        let cells = crate::sources::cells_in(&flow.m, &z.shape);
        if cells.is_empty() {
            return Err(err(format!("ignition zone {} holds no cell centre", z.name), &format!("{rnode}/ignition/{}", z.name), "make the zone larger or refine the mesh in it"));
        }
        zones.push((z.clone(), cells));
    }
    // the temperature stays within the limits; the gases and the temperature step in time with
    // backward Euler, which BDF2's extrapolation would carry out of bounds after a flame
    // crossed a cell within a step
    flow.scalars[temperature].spec.bounds = Some((r.temperature_limits[0], r.temperature_limits[1]));
    for &i in gases.iter().chain([&temperature]) {
        flow.scalars[i].first_order_time = true;
    }
    // and so does the density in the continuity equation, or its BDF2 rate would still see a
    // flame's sudden expansion steps later and draw gas back in; each step ends with the
    // density the gases' last solve conserved mass with, as a cell the flame crosses can still
    // change its density several-fold between the last outer iterations
    if let Some(d) = flow.density.as_mut() {
        d.euler = true;
        d.conserve_steps = true;
    }
    // Bilger's β of the pure fuel and of the surroundings
    let ng = kin.gases.len();
    let mut y0: Vec<f64> = sp.components.iter().map(|c| c.initial).collect();
    y0.push((1.0 - y0.iter().sum::<f64>()).max(0.0));
    let beta_ox = thermo::bilger_beta(&kin.elements(&y0));
    let beta_fuel = kin.fuel.map_or(beta_ox, |f| {
        let mut y = vec![0.0; ng];
        y[f] = 1.0;
        thermo::bilger_beta(&kin.elements(&y))
    });
    let n = flow.m.n_cells();
    let steps = kin.steps.len();
    Ok(Some(ReactionRun {
        kin,
        mechanism: r.mechanism.clone(),
        gases,
        temperature,
        rho_ref: mat.density,
        c_ref: th.specific_heat,
        limits: r.temperature_limits,
        zones,
        transient: phys.time == Time::Transient,
        beta: [beta_fuel, beta_ox],
        rates: vec![vec![0.0; n]; steps],
        heat: vec![0.0; n],
        clipped: [0, 0],
        clipped_most: 0,
        released: 0.0,
        burned: 0.0,
        xi: vec![vec![0.0; n]; steps],
    }))
}

impl ReactionRun {
    /// Mass fractions of every gas in cell `c` (the carrier last), within [0, 1].
    fn fractions(&self, flow: &Simple, c: usize, y: &mut [f64]) {
        let mut sum = 0.0;
        for (k, &s) in self.gases.iter().enumerate() {
            y[k] = flow.scalars[s].field.cells[c].clamp(0.0, 1.0);
            sum += y[k];
        }
        y[self.gases.len()] = (1.0 - sum).max(0.0);
    }

    /// The same on boundary face `b` (index f − n_internal).
    fn boundary_fractions(&self, flow: &Simple, b: usize, y: &mut [f64]) {
        let mut sum = 0.0;
        for (k, &s) in self.gases.iter().enumerate() {
            y[k] = flow.scalars[s].field.boundary[b].clamp(0.0, 1.0);
            sum += y[k];
        }
        y[self.gases.len()] = (1.0 - sum).max(0.0);
    }

    /// The cells of the active ignition zones with their temperatures.
    fn igniting(&self, flow: &Simple, iteration: usize) -> Vec<Option<f64>> {
        self.igniting_at(flow, flow.transient.as_ref().map_or(0.0, |t| t.time), iteration)
    }

    /// The same at time `t` s (transient runs) or iteration `iteration` (steady runs).
    fn igniting_at(&self, flow: &Simple, t: f64, iteration: usize) -> Vec<Option<f64>> {
        let mut out = vec![None; flow.m.n_cells()];
        for (z, cells) in &self.zones {
            if z.active(self.transient, t, iteration) {
                for &c in cells {
                    out[c] = Some(z.temperature);
                }
            }
        }
        out
    }

    /// Work out the reactions' sources from the latest state and give them to the gases and the
    /// temperature: called before every outer iteration (`iteration`: the steady iterations done).
    ///
    /// Steady runs: each cell's reactions are solved with the cell's own transport, the cell as
    /// a stirred reactor ([`Kinetics::stirred`]): what the gas would be with the transport alone
    /// (the latest state less the last iteration's reaction sources, which that state took up)
    /// reacts against the cell's own coefficient in its transport equations. The rates at the
    /// state that gives are the sources: what they make explicit, what they use implicit about
    /// that state (Patankar), and the heat they release. Fast chemistry is then as stable as
    /// slow, and a converged run has the rates of its own state, exactly. Transient runs react
    /// after each step ([`Self::end_step`]): their gases take no source here, and the
    /// temperature only the enthalpy's correction.
    pub fn update(&mut self, flow: &mut Simple, iteration: usize) {
        let n = flow.m.n_cells();
        let ng = self.kin.gases.len();
        let ns = self.kin.steps.len();
        let rho_ref = self.rho_ref;
        // the scalars' convective (mass) flux
        let conv = flow.convective_flux().into_owned();
        let flux = match &flow.density {
            Some(d) => d.convective(&flow.flux, &conv),
            None => conv,
        };
        let mut heat_src = LinearSource { explicit: vec![0.0; n], implicit: vec![0.0; n] };
        self.enthalpy_correction(flow, &flux, &mut heat_src);
        // a transient run's reactions act after each time step's transport (Self::end_step)
        if self.transient {
            for &g in &self.gases {
                flow.scalars[g].linear_source = None;
            }
            flow.scalars[self.temperature].linear_source = Some(heat_src);
            return;
        }
        let rho: Vec<f64> = match &flow.density {
            Some(d) => d.cells.iter().map(|r| r * rho_ref).collect(),
            None => vec![rho_ref; n],
        };
        let k = flow.turbulence.as_ref().and_then(|t| t.k()).map(|k| k.to_vec());
        let eps = flow.turbulence.as_ref().and_then(|t| t.model.epsilon()).map(|e| e.into_owned());
        let ignite = self.igniting(flow, iteration);
        let t = flow.scalars[self.temperature].field.cells.clone();
        let rate = self.transport_rate(flow, &flux);
        // the sources the latest state took up
        let last: Vec<Option<LinearSource>> = self.gases.iter().map(|&s| flow.scalars[s].linear_source.clone()).collect();
        let hf: Vec<f64> = self.kin.gases.iter().map(|g| g.formation()).collect();
        let mut src: Vec<LinearSource> = (0..ng - 1).map(|_| LinearSource { explicit: vec![0.0; n], implicit: vec![0.0; n] }).collect();
        let (mut y, mut y0, mut yp) = (vec![0.0; ng], vec![0.0; ng], vec![0.0; ng]);
        let (mut q, mut xi, mut made, mut used) = (vec![0.0; ns], vec![0.0; ns], vec![0.0; ng], vec![0.0; ng]);
        for c in 0..n {
            self.fractions(flow, c, &mut y);
            let tc = t[c].clamp(self.limits[0], self.limits[1]);
            let a = rho_ref * rate[c];
            // the gas without the reactions' last sources, and its enthalpy (less the heat the
            // last sources released beyond what the gases took up)
            y0.copy_from_slice(&y);
            let mut unbalanced = 0.0;
            if last.iter().any(Option::is_some) {
                unbalanced = self.heat[c];
                for (g, ls) in last.iter().enumerate() {
                    if let Some(ls) = ls {
                        let s = ls.explicit[c] + ls.implicit[c] * y[g];
                        y0[g] -= s / rate[c];
                        unbalanced += hf[g] * rho_ref * s;
                    }
                }
            }
            let mut sum = 0.0;
            for v in y0[..ng - 1].iter_mut() {
                *v = v.clamp(0.0, 1.0);
                sum += *v;
            }
            y0[ng - 1] = (1.0 - sum).max(0.0);
            let h = self.kin.enthalpy(tc, &y) - unbalanced / a;
            let p = rho[c] * R_UNIVERSAL * tc * y.iter().zip(&self.kin.w).map(|(y, w)| y / w).sum::<f64>();
            let model = if ignite[c].is_some() { RateModel::FiniteRate } else { self.kin.model };
            let eddies = match (&k, &eps) {
                (Some(k), Some(e)) => Some(Eddies { k: k[c], epsilon: e[c] }),
                _ => None,
            };
            for (j, x) in xi.iter_mut().enumerate() {
                *x = self.xi[j][c];
            }
            self.kin.stirred(model, &y0, h, p, a, ignite[c], eddies, tc, &mut xi, &mut yp, &mut q);
            self.kin.split(&q, &mut made, &mut used);
            for (g, s) in src.iter_mut().enumerate() {
                s.explicit[c] = made[g] / rho_ref;
                s.implicit[c] = -used[g] / (rho_ref * yp[g].max(1e-12));
            }
            let hr = self.kin.heat_release(&q);
            self.heat[c] = hr;
            heat_src.explicit[c] += hr / (rho_ref * self.c_ref);
            for j in 0..ns {
                self.rates[j][c] = q[j];
                self.xi[j][c] = xi[j];
            }
        }
        for (c, hold) in ignite.iter().enumerate() {
            if let Some(th) = hold {
                heat_src.explicit[c] += HOLD_RATE * th;
                heat_src.implicit[c] -= HOLD_RATE;
            }
        }
        for (g, s) in self.gases.iter().zip(src) {
            flow.scalars[*g].linear_source = Some(s);
        }
        flow.scalars[self.temperature].linear_source = Some(heat_src);
    }

    /// Every cell's own coefficient in a gas's transport equation per unit volume, 1/s
    /// (kinematic, per ρ_ref): convection out, diffusion, the time term and a steady run's
    /// under-relaxation, as the solver assembles them for the fuel, without the reactions.
    fn transport_rate(&self, flow: &Simple, flux: &[f64]) -> Vec<f64> {
        let m = &flow.m;
        let i = self.gases[self.kin.fuel.unwrap_or(0).min(self.gases.len() - 1)];
        let field = &flow.scalars[i].field;
        let gamma = flow.scalar_face_diffusivity(i);
        let mut a = ops::convection(m, flux, field, Convection::Upwind, None);
        a.add(&ops::laplacian(m, &gamma, field, None));
        let time = flow.transient.as_ref().map(|t| (t.dt, TimeScheme::Euler));
        if let Some((dt, scheme)) = time {
            match &flow.motion {
                Some(mm) => a.add(&ops::ddt_moving(m, field, dt, scheme, 1.0, mm.vol_old.as_deref(), mm.vol_old_old.as_deref())),
                None => a.add(&ops::ddt(m, field, dt, scheme, 1.0)),
            }
        }
        if let Some(d) = &flow.density {
            let cont = d.continuity_error(m, flux, time, true);
            d.add_terms(m, &mut a, field, time, &cont);
        }
        let alpha = if flow.transient.is_none() { flow.scalar_relax } else { 1.0 };
        let vol = m.mesh.cell_volumes();
        (0..m.n_cells()).map(|c| (a.diag[c] / (alpha * vol[c])).max(1e-12)).collect()
    }

    /// The mixture's own specific heat in the energy equation: the transport of
    /// Δ = h_s(T, Y)/c_p,ref − (T − T°) (time, convection, turbulent diffusion and the density's
    /// terms, as the temperature equation has them) taken to the right-hand side, and its
    /// diagonal times (c_p/c_p,ref − 1) on both sides.
    fn enthalpy_correction(&self, flow: &Simple, flux: &[f64], src: &mut LinearSource) {
        let m = &flow.m;
        let n = m.n_cells();
        let ni = m.n_internal();
        let nb = m.mesh.n_faces() - ni;
        let ng = self.kin.gases.len();
        let tf = &flow.scalars[self.temperature].field;
        let t0 = thermo::T_STANDARD;
        let delta = |t: f64, y: &[f64]| self.kin.h_sensible(t, y) / self.c_ref - (t - t0);
        let mut y = vec![0.0; ng];
        let mut cells = vec![0.0; n];
        let mut cp = vec![0.0; n];
        for c in 0..n {
            self.fractions(flow, c, &mut y);
            cells[c] = delta(tf.cells[c], &y);
            cp[c] = self.kin.cp(tf.cells[c], &y);
        }
        let mut boundary = vec![0.0; nb];
        for (b, v) in boundary.iter_mut().enumerate() {
            self.boundary_fractions(flow, b, &mut y);
            *v = delta(tf.boundary[b], &y);
        }
        // the old time level from the old temperatures and fractions
        let old = || -> Option<Vec<f64>> {
            let t_old = tf.old.clone()?;
            let y_old: Vec<Vec<f64>> = self.gases.iter().map(|&s| flow.scalars[s].field.old.clone()).collect::<Option<_>>()?;
            Some(
                (0..n)
                    .map(|c| {
                        let mut yy = vec![0.0; ng];
                        let mut sum = 0.0;
                        for k in 0..self.gases.len() {
                            yy[k] = y_old[k][c].clamp(0.0, 1.0);
                            sum += yy[k];
                        }
                        yy[self.gases.len()] = (1.0 - sum).max(0.0);
                        delta(t_old[c], &yy)
                    })
                    .collect(),
            )
        };
        let field = ScalarField { name: "enthalpy correction".into(), cells, boundary, bcs: tf.bcs.clone(), old: old(), old_old: None, shut: tf.shut.clone(), carried: tf.carried };
        let g = crate::grad::least_squares(m, &field);
        let gl = crate::grad::for_convection(m, &field, &g, Convection::LimitedLinear);
        // turbulent diffusion only (conduction acts on the temperature itself)
        let mut gamma = vec![0.0; m.mesh.n_faces()];
        if let Some(turb) = &flow.turbulence {
            let prt = flow.scalars[self.temperature].spec.turbulent_number;
            gamma = ops::interpolate(m, &turb.nut().iter().map(|v| v / prt).collect::<Vec<f64>>());
            if let Some(d) = &flow.density {
                gamma.iter_mut().zip(&d.faces).for_each(|(gf, r)| *gf *= r);
            }
            gamma[ni..].iter_mut().for_each(|v| *v = 0.0);
        }
        let mut a = ops::transport_bounded(m, flux, &gamma, &field, &g, &gl, false);
        let time = flow.transient.as_ref().map(|t| (t.dt, TimeScheme::Euler));
        if let Some((dt, scheme)) = time {
            match &flow.motion {
                Some(mm) => a.add(&ops::ddt_moving(m, &field, dt, scheme, 1.0, mm.vol_old.as_deref(), mm.vol_old_old.as_deref())),
                None => a.add(&ops::ddt(m, &field, dt, scheme, 1.0)),
            }
        }
        if let Some(d) = &flow.density {
            let cont = d.continuity_error(m, flux, time, false);
            d.add_terms(m, &mut a, &field, time, &cont);
        }
        let res = a.residual(m, &field.cells);
        let vol = m.mesh.cell_volumes();
        for c in 0..n {
            src.explicit[c] += res[c] / vol[c];
            let gain = (cp[c] / self.c_ref - 1.0).max(0.0) * a.diag[c].max(0.0) / vol[c];
            src.explicit[c] += gain * tf.cells[c];
            src.implicit[c] -= gain;
        }
    }

    /// Count the cells the last iteration held at a temperature limit; called after every outer
    /// iteration.
    pub fn after_iteration(&mut self, flow: &Simple) {
        let t = &flow.scalars[self.temperature].field.cells;
        let lo = t.iter().filter(|&&v| v <= self.limits[0]).count();
        let hi = t.iter().filter(|&&v| v >= self.limits[1]).count();
        self.clipped = [lo, hi];
        self.clipped_most = self.clipped_most.max(lo + hi);
    }

    /// The total heat release rate, W, and the fuel burned per second, kg/s.
    pub fn totals(&self, flow: &Simple) -> (f64, f64) {
        let vol = flow.m.mesh.cell_volumes();
        let q: f64 = self.heat.iter().zip(vol).map(|(h, v)| h * v).sum();
        let burned = self.kin.fuel.map_or(0.0, |f| {
            let w = self.kin.w[f];
            -(0..vol.len()).map(|c| self.kin.steps.iter().enumerate().map(|(j, s)| s.nu[f] * self.rates[j][c]).sum::<f64>() * w * vol[c]).sum::<f64>()
        });
        (q, burned)
    }

    /// The fuel flowing in and out through the boundaries, kg/s.
    pub fn fuel_flows(&self, flow: &Simple) -> (f64, f64) {
        let Some(f) = self.kin.fuel else { return (0.0, 0.0) };
        let s = self.gases[f];
        let ni = flow.m.n_internal();
        let (mut fin, mut fout) = (0.0, 0.0);
        for (b, yb) in flow.scalars[s].field.boundary.iter().enumerate() {
            let fface = ni + b;
            let phi = flow.density.as_ref().map_or(flow.flux[fface], |d| d.mass_flux[fface]) * self.rho_ref;
            if phi < 0.0 {
                fin -= phi * yb;
            } else {
                fout += phi * yb;
            }
        }
        (fin, fout)
    }

    /// The reactions of the time step of `dt` s that has just been transported, and what they
    /// released and burned (transient runs).
    pub fn end_step(&mut self, flow: &mut Simple, dt: f64) {
        if self.transient && dt > 0.0 {
            self.react(flow, dt);
            let (q, b) = self.totals(flow);
            self.released += q * dt;
            self.burned += b * dt;
        }
    }

    /// A transient run's reactions over a time step of `dt` s, after the step's transport
    /// (operator splitting, Lie's first-order sequence): every cell reacts as a closed
    /// reactor at constant pressure and enthalpy, by backward Euler per unit mass, ξ_j =
    /// (q_j/ρ) Δt at the final state ([`Kinetics::stirred`] with a = ρ/Δt), from no reaction
    /// to the nearest state the reactions drift to; an active ignition zone holds its
    /// temperature. The gases and the temperature take the result; the elements and, outside
    /// the zones, the enthalpy stay exactly what the transport left, and the next step's
    /// continuity takes up the expansion. The rates shown are the step's mean, ξ ρ/Δt.
    fn react(&mut self, flow: &mut Simple, dt: f64) {
        let n = flow.m.n_cells();
        let (ng, ns) = (self.kin.gases.len(), self.kin.steps.len());
        let rho: Vec<f64> = match &flow.density {
            Some(d) => d.cells.iter().map(|r| r * self.rho_ref).collect(),
            None => vec![self.rho_ref; n],
        };
        let k = flow.turbulence.as_ref().and_then(|t| t.k()).map(|k| k.to_vec());
        let eps = flow.turbulence.as_ref().and_then(|t| t.model.epsilon()).map(|e| e.into_owned());
        // the zones that held during the step (the time has moved on to its end)
        let start = flow.transient.as_ref().map_or(0.0, |t| t.time - dt);
        let ignite = self.igniting_at(flow, start, 0);
        let (mut y, mut yp, mut q) = (vec![0.0; ng], vec![0.0; ng], vec![0.0; ns]);
        let mut xi = vec![0.0; ns];
        let mut held = [0, 0];
        for c in 0..n {
            self.fractions(flow, c, &mut y);
            let t0 = flow.scalars[self.temperature].field.cells[c].clamp(self.limits[0], self.limits[1]);
            let h = self.kin.enthalpy(t0, &y);
            let molar = |y: &[f64]| y.iter().zip(&self.kin.w).map(|(y, w)| y / w).sum::<f64>();
            let p = rho[c] * R_UNIVERSAL * t0 * molar(&y);
            let model = if ignite[c].is_some() { RateModel::FiniteRate } else { self.kin.model };
            let eddies = match (&k, &eps) {
                (Some(k), Some(e)) => Some(Eddies { k: k[c], epsilon: e[c] }),
                _ => None,
            };
            xi.iter_mut().for_each(|x| *x = 0.0);
            // the rate per unit mass at the final state: a = ρ/Δt at its density, a few passes
            let (mut a, mut t) = (rho[c] / dt, t0);
            for _ in 0..4 {
                t = self.kin.stirred(model, &y, h, p, a, ignite[c], eddies, t, &mut xi, &mut yp, &mut q);
                let next = p / (R_UNIVERSAL * t * molar(&yp)) / dt;
                let done = (next - a).abs() <= 1e-9 * a;
                a = next;
                if done {
                    break;
                }
            }
            let tc = t.clamp(self.limits[0], self.limits[1]);
            if tc > t {
                held[0] += 1;
            } else if tc < t {
                held[1] += 1;
            }
            for (g, &s) in self.gases.iter().enumerate() {
                flow.scalars[s].field.cells[c] = yp[g];
            }
            flow.scalars[self.temperature].field.cells[c] = tc;
            for j in 0..ns {
                q[j] = xi[j] * rho[c] / dt;
                self.rates[j][c] = q[j];
                self.xi[j][c] = xi[j];
            }
            self.heat[c] = self.kin.heat_release(&q);
        }
        self.clipped = held;
        self.clipped_most = self.clipped_most.max(held[0] + held[1]);
    }

    /// Fields for scenes and reports.
    pub fn fields(&self, flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
        let info = |name: &str, unit: &str| FieldInfo { name: name.into(), unit: unit.into(), components: 1 };
        let n = flow.m.n_cells();
        let mut out = vec![(info("Heat release rate", "W/m³"), self.heat.clone())];
        for (j, r) in self.rates.iter().enumerate() {
            let name = if self.rates.len() == 1 { "Reaction rate".to_string() } else { format!("Reaction rate {}", j + 1) };
            out.push((info(&name, "mol/(m³·s)"), r.clone()));
        }
        let mut y = vec![0.0; self.kin.gases.len()];
        let (mut z, mut phi) = (vec![0.0; n], vec![0.0; n]);
        let span = self.beta[0] - self.beta[1];
        for c in 0..n {
            self.fractions(flow, c, &mut y);
            let e = self.kin.elements(&y);
            z[c] = if span.abs() > 0.0 { ((thermo::bilger_beta(&e) - self.beta[1]) / span).clamp(0.0, 1.0) } else { 0.0 };
            phi[c] = thermo::equivalence_ratio(&e);
        }
        out.push((info("Mixture fraction", ""), z));
        out.push((info("Equivalence ratio", ""), phi));
        out
    }

    /// Notes for the end of a run.
    pub fn report_lines(&self, flow: &Simple) -> Vec<String> {
        let mut v = vec![];
        let (q, burned) = self.totals(flow);
        let model = match self.kin.model {
            RateModel::FiniteRate => "finite rate",
            RateModel::EddyDissipation => "eddy dissipation",
            RateModel::FiniteRateEddyDissipation => "finite rate / eddy dissipation",
        };
        v.push(format!("Reactions ({}, {model}): heat release {}", self.mechanism, fluidcraft_case::fire::power(q)));
        if let Some(f) = self.kin.fuel {
            let name = &self.kin.names[f];
            let (fin, fout) = self.fuel_flows(flow);
            if fin > 0.0 {
                v.push(format!(
                    "{name} burned {} of {} coming in ({:.1} %); {} leaves unburned ({:.1} %)",
                    mass_rate(burned),
                    mass_rate(fin),
                    100.0 * burned / fin,
                    mass_rate(fout),
                    100.0 * fout / fin
                ));
            } else {
                v.push(format!("{name} burning at {}", mass_rate(burned)));
            }
            if self.transient && self.burned > 0.0 {
                v.push(format!("So far: {} of {name} burned, {:.4} MJ released", mass(self.burned), self.released / 1e6));
            }
        }
        let t = &flow.scalars[self.temperature].field.cells;
        let hottest = t.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        v.push(format!("Hottest gas {hottest:.0} K"));
        if self.clipped_most > 0 {
            v.push(format!(
                "The temperature was held within its limits ({:.0}–{:.0} K) in up to {} cells, {} at the last iteration: the solution is not to be trusted there",
                self.limits[0],
                self.limits[1],
                self.clipped_most,
                self.clipped[0] + self.clipped[1]
            ));
        }
        v
    }

    /// Write the totals of a transient run, the reactions' rates and heat, how far every reaction went in every cell
    /// (the next update starts its cells there, and a cell that burns can have a solution that does not), and the
    /// sources the gases took up last in a steady run (the next update starts from the state without them).
    pub fn save(&self, flow: &Simple, w: &mut Writer) {
        w.f64("reactions.released", self.released);
        w.f64("reactions.burned", self.burned);
        w.f64s("reactions.heat", &self.heat);
        for (j, (x, q)) in self.xi.iter().zip(&self.rates).enumerate() {
            w.f64s(&format!("reactions.extent.{j}"), x);
            w.f64s(&format!("reactions.rate.{j}"), q);
        }
        for (g, &s) in self.gases.iter().enumerate() {
            if let Some(l) = &flow.scalars[s].linear_source {
                w.f64s(&format!("reactions.source.{g}.explicit"), &l.explicit);
                w.f64s(&format!("reactions.source.{g}.implicit"), &l.implicit);
            }
        }
    }

    /// Read what [`ReactionRun::save`] wrote (a checkpoint without it starts the totals at zero, and
    /// the cells without a reaction).
    pub fn load(&mut self, flow: &mut Simple, r: &Reader) -> Result<(), CheckpointError> {
        if r.has("reactions.released") {
            self.released = r.f64("reactions.released")?;
            self.burned = r.f64("reactions.burned")?;
        }
        if r.has("reactions.heat") {
            r.f64s_into("reactions.heat", &mut self.heat)?;
        }
        for (j, (x, q)) in self.xi.iter_mut().zip(self.rates.iter_mut()).enumerate() {
            for (name, v) in [(format!("reactions.extent.{j}"), x), (format!("reactions.rate.{j}"), q)] {
                if r.has(&name) {
                    r.f64s_into(&name, v)?;
                }
            }
        }
        for (g, &s) in self.gases.iter().enumerate() {
            let name = |part: &str| format!("reactions.source.{g}.{part}");
            flow.scalars[s].linear_source = match r.has(&name("explicit")) {
                true => Some(LinearSource { explicit: r.f64s(&name("explicit"))?, implicit: r.f64s(&name("implicit"))? }),
                false => None,
            };
        }
        Ok(())
    }
}

/// A mass in g or kg.
fn mass(kg: f64) -> String {
    if kg.abs() < 1.0 {
        format!("{:.4} g", kg * 1e3)
    } else {
        format!("{kg:.4} kg")
    }
}

/// A mass flow in g/s or kg/s.
fn mass_rate(kg_s: f64) -> String {
    if kg_s.abs() < 1.0 {
        format!("{:.4} g/s", kg_s * 1e3)
    } else {
        format!("{kg_s:.4} kg/s")
    }
}
