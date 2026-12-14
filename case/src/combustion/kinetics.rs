// SPDX-License-Identifier: AGPL-3.0-or-later
//! The rate laws of reacting flow, compiled for a mixture: what a solver evaluates in every
//! cell.
//!
//! Reaction j goes at q_j, mol/(m³·s), and gas k is produced at
//! ω_k = W_k Σ_j (ν″_kj − ν′_kj) q_j, kg/(m³·s); the heat it releases is
//! Σ_j q_j (−Σ_k (ν″_kj − ν′_kj) h°_f,k), W/m³, with the molar heats of formation h°_f.
//!
//! * Finite rate: q = k_f(T) Π C_k^n_k − k_r(T) Π C_k^m_k with the concentrations
//!   C_k = ρ Y_k/W_k (mol/m³) and the Arrhenius constants k = A T^b exp(−E/(R T)). An order
//!   below one makes the rate's slope infinite where the gas runs out; there the rate goes
//!   linearly to zero below 10⁻⁹ of the total concentration (C max(C, ε)^(n−1)), which
//!   changes nothing measurable and keeps the rate finite and the gas from going negative.
//! * Eddy dissipation (Magnussen & Hjertager, *On mathematical modeling of turbulent
//!   combustion with special emphasis on soot formation and combustion*, 16th Symposium
//!   (International) on Combustion, 1977, 719–729): q = A ρ (ε/k) min(min_R Y_R/(ν′_R W_R),
//!   B Σ_P Y_P/Σ_P ν″_P W_P), with A = 4 and B = 0.5: mixing by the large eddies, whose
//!   lifetime is k/ε, limits the rate; the scarcest reactant, or the hot products that must
//!   mix in, decides it.
//! * Finite rate / eddy dissipation: the smaller of the two in each cell, so that cold gas,
//!   where the kinetics are slow, does not burn however turbulent it is (Poinsot & Veynante,
//!   *Theoretical and Numerical Combustion*, 2nd ed. 2005, ch. 5–6, on the eddy-break-up
//!   family and its limits; Warnatz, Maas & Dibble, *Combustion*, 4th ed. 2006, on turbulent
//!   reactive flows).
//!
//! The perfectly stirred reactor (Turns 2012, §6.4) is here as well: the exact steady state of
//! one global reaction in a well-mixed volume, which the solver's tests compare with.

use super::thermo::{self, Thermo, ATOMIC_WEIGHTS, T_STANDARD};
use super::{RateModel, Reactions};
use crate::gas::R_UNIVERSAL;
use crate::species::Species;

/// Concentrations below this share of the total take the linear form of a rate order below one.
pub const ORDER_FLOOR: f64 = 1e-9;

/// The thermodynamics of one gas of a mixture.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GasThermo {
    /// NASA polynomials and a heat of formation.
    Nasa(&'static Thermo),
    /// Only a constant specific heat (J/(kg·K)) and molar mass (kg/mol): a gas without data,
    /// which may not react.
    Constant { cp: f64, molar_mass: f64 },
}

impl GasThermo {
    /// Molar mass, kg/mol.
    pub fn molar_mass(&self) -> f64 {
        match self {
            GasThermo::Nasa(t) => t.molar_mass(),
            GasThermo::Constant { molar_mass, .. } => *molar_mass,
        }
    }

    /// Specific heat, J/(kg·K).
    pub fn cp(&self, t: f64) -> f64 {
        match self {
            GasThermo::Nasa(g) => g.cp(t),
            GasThermo::Constant { cp, .. } => *cp,
        }
    }

    /// Sensible enthalpy h(T) − h(298.15 K), J/kg.
    pub fn h_sensible(&self, t: f64) -> f64 {
        match self {
            GasThermo::Nasa(g) => g.h_sensible(t),
            GasThermo::Constant { cp, .. } => cp * (t - T_STANDARD),
        }
    }

    /// Heat of formation, J/kg (zero for a gas without data).
    pub fn formation(&self) -> f64 {
        match self {
            GasThermo::Nasa(g) => g.formation(),
            GasThermo::Constant { .. } => 0.0,
        }
    }

    /// Atoms of C, H, O and N per molecule (none known for a gas without data).
    pub fn atoms(&self) -> [f64; 4] {
        match self {
            GasThermo::Nasa(g) => g.atoms,
            GasThermo::Constant { .. } => [0.0; 4],
        }
    }
}

/// One reaction, by the mixture's gas indices.
#[derive(Clone, Debug, PartialEq)]
pub struct Step {
    /// (gas, ν′) of the reactants.
    pub reactants: Vec<(usize, f64)>,
    /// (gas, ν″) of the products.
    pub products: Vec<(usize, f64)>,
    /// ν″ − ν′ of every gas of the mixture.
    pub nu: Vec<f64>,
    pub forward: super::Arrhenius,
    /// (gas, order) of the forward rate.
    pub orders: Vec<(usize, f64)>,
    /// The reverse rate and its (gas, order).
    pub reverse: Option<(super::Arrhenius, Vec<(usize, f64)>)>,
    /// Heat released per mole of reaction, J/mol (positive: exothermic).
    pub heat: f64,
    /// The balanced equation.
    pub equation: String,
}

/// The reactions of a mixture, ready to evaluate.
#[derive(Clone, Debug, PartialEq)]
pub struct Kinetics {
    /// The mixture's gases: the components in their order, then the carrier.
    pub gases: Vec<GasThermo>,
    /// Their molar masses, kg/mol.
    pub w: Vec<f64>,
    /// Their names (formulas).
    pub names: Vec<String>,
    pub steps: Vec<Step>,
    pub model: RateModel,
    /// Eddy-dissipation A and B.
    pub edm: [f64; 2],
    pub cutoff: Option<f64>,
    /// The fuel's index (the first reactant of the first reaction that is not oxygen).
    pub fuel: Option<usize>,
}

/// The turbulence of a cell for eddy dissipation: k (m²/s²) and ε (m²/s³).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Eddies {
    pub k: f64,
    pub epsilon: f64,
}

impl Kinetics {
    /// Compile the reactions `r` of mixture `sp` (its components, then its carrier).
    pub fn new(r: &Reactions, sp: &Species) -> Result<Kinetics, String> {
        if let Some(p) = r.problem() {
            return Err(p);
        }
        let mut gases = vec![];
        let mut names = vec![];
        let mut ids: Vec<Option<&'static str>> = vec![];
        let carrier_props = sp.carrier_props().ok_or_else(|| format!("the carrier gas \"{}\" has no properties", sp.carrier))?;
        let all = sp.components.iter().map(|c| (c.gas.as_str(), c.props(), c.properties.is_some(), c.label())).chain(std::iter::once((
            sp.carrier.as_str(),
            Some(carrier_props),
            sp.carrier_properties.is_some(),
            sp.carrier.clone(),
        )));
        for (gas, props, own, label) in all {
            let props = props.ok_or_else(|| format!("gas \"{gas}\" has no properties"))?;
            match (own, thermo::thermo(gas)) {
                (false, Some(t)) => {
                    gases.push(GasThermo::Nasa(t));
                    ids.push(Some(t.id));
                    names.push(t.formula());
                }
                _ => {
                    gases.push(GasThermo::Constant { cp: props.specific_heat, molar_mass: props.molar_mass });
                    ids.push(None);
                    names.push(label);
                }
            }
        }
        let carrier = gases.len() - 1;
        let index = |g: &str| -> Result<usize, String> {
            let id = thermo::thermo(g).map(|t| t.id).ok_or_else(|| format!("\"{g}\" has no thermodynamic data"))?;
            let k = ids
                .iter()
                .position(|i| *i == Some(id))
                .ok_or_else(|| format!("{} takes part in the reactions but is not a gas of the mixture", thermo::thermo(g).map_or(g.to_string(), |t| t.formula())))?;
            if k == carrier {
                return Err(format!("{} takes part in the reactions and is the carrier gas: make nitrogen the carrier", names[k]));
            }
            Ok(k)
        };
        let mut steps = vec![];
        for reaction in &r.reactions {
            let st = reaction.stoichiometry()?;
            let reactants: Vec<(usize, f64)> = st.reactants.iter().map(|(g, n)| Ok((index(g)?, *n))).collect::<Result<_, String>>()?;
            let products: Vec<(usize, f64)> = st.products.iter().map(|(g, n)| Ok((index(g)?, *n))).collect::<Result<_, String>>()?;
            let mut nu = vec![0.0; gases.len()];
            for &(k, n) in &reactants {
                nu[k] -= n;
            }
            for &(k, n) in &products {
                nu[k] += n;
            }
            let orders = if reaction.orders.is_empty() { reactants.clone() } else { reaction.orders.iter().map(|(g, n)| Ok((index(g)?, *n))).collect::<Result<_, String>>()? };
            let reverse = match &reaction.reverse {
                None => None,
                Some(rv) => {
                    let o = if rv.orders.is_empty() { products.clone() } else { rv.orders.iter().map(|(g, n)| Ok((index(g)?, *n))).collect::<Result<_, String>>()? };
                    Some((rv.rate, o))
                }
            };
            let heat = -nu.iter().zip(&gases).map(|(n, g)| n * g.formation() * g.molar_mass()).sum::<f64>();
            steps.push(Step { reactants, products, nu, forward: reaction.rate, orders, reverse, heat, equation: st.to_string() });
        }
        let fuel = r.fuel().and_then(|f| index(&f).ok());
        let e = r.eddy_dissipation;
        let w = gases.iter().map(|g| g.molar_mass()).collect();
        Ok(Kinetics { gases, w, names, steps, model: r.rate.value, edm: [e.a, e.b], cutoff: r.cutoff_temperature, fuel })
    }

    /// Molar masses of the gases, kg/mol.
    pub fn molar_masses(&self) -> Vec<f64> {
        self.w.clone()
    }

    /// The rate of every reaction, mol/(m³·s), in gas at temperature `t` K and density `rho`
    /// kg/m³ with mass fractions `y` (every gas, the carrier last), under rate model `model`
    /// (`eddies`: the cell's turbulence, None without).
    pub fn rates(&self, model: RateModel, t: f64, rho: f64, y: &[f64], eddies: Option<Eddies>, out: &mut [f64]) {
        let w = &self.w;
        let c: Vec<f64> = y.iter().zip(w).map(|(y, w)| rho * y.max(0.0) / w).collect();
        let floor = ORDER_FLOOR * c.iter().sum::<f64>();
        let power = |ck: f64, n: f64| -> f64 {
            if n == 1.0 {
                ck
            } else if n >= 1.0 {
                ck.powf(n)
            } else {
                ck * ck.max(floor).max(1e-300).powf(n - 1.0)
            }
        };
        let kinetic_off = self.cutoff.is_some_and(|tc| t < tc);
        for (s, q) in self.steps.iter().zip(out.iter_mut()) {
            let fr = || -> f64 {
                if kinetic_off {
                    return 0.0;
                }
                let mut qf = s.forward.k(t);
                for &(k, n) in &s.orders {
                    qf *= power(c[k], n);
                }
                let mut qr = 0.0;
                if let Some((a, orders)) = &s.reverse {
                    qr = a.k(t);
                    for &(k, n) in orders {
                        qr *= power(c[k], n);
                    }
                }
                qf - qr
            };
            let edm = || -> f64 {
                let Some(e) = eddies else { return 0.0 };
                let mix = e.epsilon.max(0.0) / e.k.max(1e-12);
                let reactants = s.reactants.iter().map(|&(k, n)| y[k].max(0.0) / (n * w[k])).fold(f64::INFINITY, f64::min);
                let (py, pw) = s.products.iter().fold((0.0, 0.0), |(a, b), &(k, n)| (a + y[k].max(0.0), b + n * w[k]));
                let products = self.edm[1] * py / pw;
                self.edm[0] * rho * mix * reactants.min(products)
            };
            *q = match model {
                RateModel::FiniteRate => fr(),
                RateModel::EddyDissipation => edm(),
                RateModel::FiniteRateEddyDissipation => fr().min(edm()),
            };
        }
    }

    /// The production of every gas, kg/(m³·s), from the reaction rates `q`.
    pub fn production(&self, q: &[f64], out: &mut [f64]) {
        out.iter_mut().for_each(|v| *v = 0.0);
        for (s, q) in self.steps.iter().zip(q) {
            for (o, n) in out.iter_mut().zip(&s.nu) {
                *o += n * q;
            }
        }
        for (o, g) in out.iter_mut().zip(&self.gases) {
            *o *= g.molar_mass();
        }
    }

    /// What the reaction rates `q` make of every gas, split into what is produced and what is
    /// consumed, kg/(m³·s), both zero or more: the consumption goes into a solver's matrix as
    /// an implicit term proportional to the gas's own fraction (Patankar, *Numerical Heat
    /// Transfer and Fluid Flow*, 1980, §7.2), so the gas cannot be consumed below zero.
    pub fn split(&self, q: &[f64], made: &mut [f64], used: &mut [f64]) {
        made.iter_mut().for_each(|v| *v = 0.0);
        used.iter_mut().for_each(|v| *v = 0.0);
        for (s, q) in self.steps.iter().zip(q) {
            for (k, n) in s.nu.iter().enumerate() {
                let r = n * q;
                if r > 0.0 {
                    made[k] += r;
                } else {
                    used[k] -= r;
                }
            }
        }
        for (k, g) in self.gases.iter().enumerate() {
            made[k] *= g.molar_mass();
            used[k] *= g.molar_mass();
        }
    }

    /// Heat released per unit volume and time by the rates `q`, W/m³.
    pub fn heat_release(&self, q: &[f64]) -> f64 {
        self.steps.iter().zip(q).map(|(s, q)| s.heat * q).sum()
    }

    /// Specific heat of the mixture `y` at `t` K, J/(kg·K).
    pub fn cp(&self, t: f64, y: &[f64]) -> f64 {
        self.gases.iter().zip(y).map(|(g, y)| y * g.cp(t)).sum()
    }

    /// Sensible enthalpy of the mixture `y` at `t` K, J/kg.
    pub fn h_sensible(&self, t: f64, y: &[f64]) -> f64 {
        self.gases.iter().zip(y).map(|(g, y)| y * g.h_sensible(t)).sum()
    }

    /// Enthalpy with the heats of formation, J/kg.
    pub fn enthalpy(&self, t: f64, y: &[f64]) -> f64 {
        self.gases.iter().zip(y).map(|(g, y)| y * (g.h_sensible(t) + g.formation())).sum()
    }

    /// The temperature at which the mixture `y` has enthalpy `h` (with the heats of formation),
    /// K: Newton's method from `guess`, kept between 50 and 6000 K by bisection.
    pub fn temperature(&self, y: &[f64], h: f64, guess: f64) -> f64 {
        let (mut lo, mut hi) = (50.0, 6000.0);
        let mut t = guess.clamp(lo, hi);
        for _ in 0..100 {
            let f = self.enthalpy(t, y) - h;
            if f > 0.0 {
                hi = t;
            } else {
                lo = t;
            }
            let mut next = t - f / self.cp(t, y).max(1e-9);
            if !(next > lo && next < hi) {
                next = 0.5 * (lo + hi);
            }
            if (next - t).abs() < 1e-11 * t {
                return next;
            }
            t = next;
        }
        t
    }

    /// Mass fractions of C, H, O and N in the mixture `y`.
    pub fn elements(&self, y: &[f64]) -> [f64; 4] {
        let mut z = [0.0; 4];
        for (g, y) in self.gases.iter().zip(y) {
            let (a, m) = (g.atoms(), g.molar_mass());
            for e in 0..4 {
                z[e] += y * a[e] * ATOMIC_WEIGHTS[e] / m;
            }
        }
        z
    }

    /// The mixture `y` burnt as far as the reactions take it when each runs forward until one
    /// of its reactants is gone, in turn and over again (complete combustion for one step).
    pub fn burnt(&self, y: &[f64]) -> Vec<f64> {
        let w = self.molar_masses();
        let mut out = y.to_vec();
        for _ in 0..50 {
            let mut moved = 0.0;
            for s in &self.steps {
                let xi = s.reactants.iter().map(|&(k, n)| out[k].max(0.0) / (n * w[k])).fold(f64::INFINITY, f64::min);
                if !(xi.is_finite() && xi > 0.0) {
                    continue;
                }
                for (k, n) in s.nu.iter().enumerate() {
                    out[k] += n * w[k] * xi;
                }
                for &(k, _) in &s.reactants {
                    if out[k].abs() < 1e-15 {
                        out[k] = 0.0;
                    }
                }
                moved += xi;
            }
            if moved < 1e-15 {
                break;
            }
        }
        out
    }

    /// Gas `y0` with enthalpy `h` J/kg (heats of formation included) at pressure `p` Pa, or at
    /// temperature `hold` K, moved on by the extents `xi` (mol of each reaction per kg):
    /// Y = y0 + Σ_j ν_j W ξ_j into `y`, the rates there into `q`; returns the temperature.
    #[allow(clippy::too_many_arguments)]
    fn state(&self, model: RateModel, y0: &[f64], h: f64, p: f64, hold: Option<f64>, eddies: Option<Eddies>, xi: &[f64], guess: f64, y: &mut [f64], q: &mut [f64]) -> f64 {
        y.copy_from_slice(y0);
        for (s, x) in self.steps.iter().zip(xi) {
            for (k, n) in s.nu.iter().enumerate() {
                if *n != 0.0 {
                    y[k] += n * self.w[k] * x;
                }
            }
        }
        y.iter_mut().for_each(|v| *v = v.max(0.0));
        let t = hold.unwrap_or_else(|| self.temperature(y, h, guess));
        self.rates(model, t, density(self, p, t, y), y, eddies, q);
        t
    }

    /// A cell's reactions solved together with its own transport, the cell taken as a perfectly
    /// stirred reactor (point-implicit chemistry): gas `y0` with enthalpy `h` J/kg (heats of
    /// formation included) comes in at `a` kg/(m³·s), the cell's own coefficient in its
    /// transport equations per unit volume (ρ/Δt and more in a transient run), and reacts at
    /// pressure `p` Pa, or at temperature `hold` K where an ignition zone holds it. The extents
    /// ξ_j, mol of reaction j per kg, satisfy ξ_j = q_j(T, ρ, Y)/a with Y = y0 + Σ_j ν_j W ξ_j
    /// and T from h: the reactor's balances (Turns 2012, §6.4).
    ///
    /// Such a reactor can have several steady states: cold, burning, and an unstable one
    /// between them. Each extent goes from its last value in `xi` to the nearest root in the
    /// direction the reactor drifts from there (towards more reaction where the reactions make
    /// more than flows through, towards less where they make less), so a cold cell stays cold
    /// until something lights it and a burning one keeps burning. Several reactions take turns
    /// (Gauss–Seidel). Returns the temperature; `xi`, `y` and `q` (mol/(m³·s)) hold the state.
    #[allow(clippy::too_many_arguments)]
    pub fn stirred(
        &self,
        model: RateModel,
        y0: &[f64],
        h: f64,
        p: f64,
        a: f64,
        hold: Option<f64>,
        eddies: Option<Eddies>,
        guess: f64,
        xi: &mut [f64],
        y: &mut [f64],
        q: &mut [f64],
    ) -> f64 {
        let ns = self.steps.len();
        let a = a.max(1e-300);
        let mut t = guess;
        let mut base = y0.to_vec();
        let sweeps = if ns == 1 { 1 } else { 100 };
        for _ in 0..sweeps {
            let mut moved: f64 = 0.0;
            for j in 0..ns {
                // what the other reactions leave, and the extents that keep every gas there
                base.copy_from_slice(y0);
                for (i, (s, x)) in self.steps.iter().zip(xi.iter()).enumerate() {
                    if i != j {
                        for (k, n) in s.nu.iter().enumerate() {
                            base[k] += n * self.w[k] * x;
                        }
                    }
                }
                let s = &self.steps[j];
                let (mut lo, mut hi) = (if s.reverse.is_some() { f64::NEG_INFINITY } else { 0.0 }, f64::INFINITY);
                for (k, n) in s.nu.iter().enumerate() {
                    if *n < 0.0 {
                        hi = hi.min(base[k].max(0.0) / (-n * self.w[k]));
                    } else if *n > 0.0 {
                        lo = lo.max(-base[k] / (n * self.w[k]));
                    }
                }
                let hi = hi.max(lo);
                let before = xi[j];
                let root = {
                    let mut g = |x: f64| -> f64 {
                        xi[j] = x;
                        t = self.state(model, y0, h, p, hold, eddies, xi, t, y, q);
                        x - q[j] / a
                    };
                    nearest_root(&mut g, before.clamp(lo, hi), lo, hi)
                };
                xi[j] = root;
                moved = moved.max((root - before).abs() / (hi - lo).max(1e-300));
            }
            if moved < 1e-10 {
                break;
            }
        }
        self.state(model, y0, h, p, hold, eddies, xi, t, y, q)
    }
}

/// The root of `g` in [lo, hi] (g(lo) ≤ 0 ≤ g(hi)) nearest to `x0` in the direction g drives it:
/// up where g < 0, down where g > 0. Steps of growing length find where g changes sign; the
/// Illinois variant of regula falsi (Dowell & Jarratt, *BIT* 11, 1971, 168–174) then closes in.
fn nearest_root(g: &mut impl FnMut(f64) -> f64, x0: f64, lo: f64, hi: f64) -> f64 {
    let span = hi - lo;
    if span.is_nan() || span <= 0.0 {
        return x0;
    }
    let tol = 1e-13 * span;
    let (mut a, mut ga) = (x0, g(x0));
    if ga.abs() <= tol {
        return a;
    }
    let end = if ga < 0.0 { hi } else { lo };
    let mut frac = 1.0 / 4096.0;
    let (mut b, mut gb);
    loop {
        b = if frac >= 1.0 { end } else { a + (end - a) * frac };
        gb = g(b);
        if gb == 0.0 {
            return b;
        }
        if (gb < 0.0) != (ga < 0.0) {
            break;
        }
        if b == end {
            return end;
        }
        a = b;
        ga = gb;
        frac *= 4.0;
    }
    let mut side = 0;
    let mut c = b;
    for _ in 0..200 {
        if (b - a).abs() <= tol {
            break;
        }
        c = (a * gb - b * ga) / (gb - ga);
        let gc = g(c);
        if gc.abs() <= tol {
            return c;
        }
        if (gc < 0.0) == (gb < 0.0) {
            b = c;
            gb = gc;
            if side == -1 {
                ga *= 0.5;
            }
            side = -1;
        } else {
            a = c;
            ga = gc;
            if side == 1 {
                gb *= 0.5;
            }
            side = 1;
        }
    }
    c
}

/// The ideal-gas density of mixture `y` (gases of `kin`) at `t` K and pressure `p` Pa, kg/m³.
pub fn density(kin: &Kinetics, p: f64, t: f64, y: &[f64]) -> f64 {
    let inv: f64 = y.iter().zip(&kin.gases).map(|(y, g)| y / g.molar_mass()).sum();
    p / (R_UNIVERSAL * t * inv)
}

/// The steady state of a perfectly stirred reactor (Turns 2012, §6.4) with one reaction: gas
/// `y_in` at `t_in` K flows through a volume `v` m³ at `mdot` kg/s and pressure `p` Pa, burning
/// at the finite rate. With the extent ξ (mol of reaction per kg of gas through), Y = Y_in +
/// ν W ξ and the enthalpy is the inflow's; ξ = q(T, Y) V/ṁ. Returns (ξ, T, Y) of the burning
/// state: the largest root, found by bisection from complete burning down. None when the
/// reactor does not burn.
pub fn psr(kin: &Kinetics, p: f64, y_in: &[f64], t_in: f64, v: f64, mdot: f64) -> Option<(f64, f64, Vec<f64>)> {
    let s = kin.steps.first()?;
    let w = kin.molar_masses();
    let h_in = kin.enthalpy(t_in, y_in);
    let xi_max = s.reactants.iter().map(|&(k, n)| y_in[k] / (n * w[k])).fold(f64::INFINITY, f64::min);
    let state = |xi: f64| -> (f64, Vec<f64>) {
        let y: Vec<f64> = y_in.iter().zip(&s.nu).zip(&w).map(|((y, n), w)| y + n * w * xi).collect();
        let t = kin.temperature(&y, h_in, 1500.0);
        (t, y)
    };
    let mut q = vec![0.0; kin.steps.len()];
    let mut f = |xi: f64| -> f64 {
        let (t, y) = state(xi);
        kin.rates(RateModel::FiniteRate, t, density(kin, p, t, &y), &y, None, &mut q);
        xi - q[0] * v / mdot
    };
    // scan down from complete burning for the first sign change
    let n = 2000;
    let mut hi = xi_max * (1.0 - 1e-12);
    let mut f_hi = f(hi);
    for i in 1..=n {
        let lo = xi_max * (1.0 - i as f64 / n as f64);
        let f_lo = f(lo);
        if f_lo <= 0.0 && f_hi >= 0.0 {
            let (mut a, mut b) = (lo, hi);
            for _ in 0..200 {
                let m = 0.5 * (a + b);
                if f(m) > 0.0 {
                    b = m;
                } else {
                    a = m;
                }
            }
            let xi = 0.5 * (a + b);
            if xi < 1e-6 * xi_max {
                return None;
            }
            let (t, y) = state(xi);
            return Some((xi, t, y));
        }
        hi = lo;
        f_hi = f_lo;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::combustion::{preset, thermo::air_oxygen};
    use crate::species::{Component, Species};

    /// Nitrogen with methane, oxygen and the products, the mixture of a methane flame.
    fn mixture(mech: &str, gases: &[&str]) -> (Species, Kinetics) {
        let mut sp = Species { carrier: "n2".into(), ..Species::default() };
        sp.components = gases.iter().map(|g| Component::of(g)).collect();
        let r = preset(mech).unwrap();
        let k = Kinetics::new(&r, &sp).unwrap();
        (sp, k)
    }

    /// Stoichiometric methane in air: CH4 at 5.52 % by mass.
    fn stoichiometric(kin: &Kinetics) -> Vec<f64> {
        let w = kin.molar_masses();
        let o2 = air_oxygen();
        let yf = 1.0 / (1.0 + 2.0 * w[1] / w[0] / o2);
        let mut y = vec![0.0; kin.gases.len()];
        y[0] = yf;
        y[1] = (1.0 - yf) * o2;
        *y.last_mut().unwrap() = (1.0 - yf) * (1.0 - o2);
        y
    }

    /// A reacting cell conserves C, H, O and N, and mass, to round-off, whatever the rates.
    #[test]
    fn reacting_cell_conserves_elements() {
        let (_, kin) = mixture("methane_2step", &["ch4", "o2", "co", "h2o", "co2"]);
        let y = [0.03, 0.15, 0.02, 0.06, 0.04, 0.70];
        let mut q = vec![0.0; 2];
        let mut w = vec![0.0; 6];
        for model in RateModel::ALL {
            kin.rates(model, 1900.0, 0.18, &y, Some(Eddies { k: 2.0, epsilon: 50.0 }), &mut q);
            assert!(q.iter().all(|q| q.is_finite() && q.abs() > 0.0), "{model:?} {q:?}");
            kin.production(&q, &mut w);
            let mass: f64 = w.iter().sum();
            let scale: f64 = w.iter().map(|v| v.abs()).sum();
            assert!(mass.abs() < 1e-14 * scale, "mass {mass} of {scale}");
            for (e, aw) in ATOMIC_WEIGHTS.iter().enumerate() {
                let z: f64 = kin.gases.iter().zip(&w).map(|(g, w)| w * g.atoms()[e] * aw / g.molar_mass()).sum();
                assert!(z.abs() < 1e-14 * scale, "element {e}: {z}");
            }
            // made − used = production
            let (mut made, mut used) = (vec![0.0; 6], vec![0.0; 6]);
            kin.split(&q, &mut made, &mut used);
            for k in 0..6 {
                assert!((made[k] - used[k] - w[k]).abs() < 1e-12 * scale);
            }
        }
        // a cell burnt step by step keeps its elements
        let y0 = [0.05, 0.22, 0.0, 0.0, 0.0, 0.73];
        let mut yk = y0.to_vec();
        for _ in 0..200 {
            kin.rates(RateModel::FiniteRate, 2000.0, 0.17, &yk, None, &mut q);
            kin.production(&q, &mut w);
            let dt = 1e-6;
            for k in 0..6 {
                yk[k] += dt * w[k] / 0.17;
            }
        }
        let (z0, z1) = (kin.elements(&y0), kin.elements(&yk));
        for e in 0..4 {
            assert!((z0[e] - z1[e]).abs() < 1e-15, "{e}: {} {}", z0[e], z1[e]);
        }
        assert!(yk[0] < 0.9 * y0[0], "it burnt: {}", yk[0]);
    }

    /// The adiabatic flame temperature of stoichiometric methane–air from 298.15 K at constant
    /// pressure, burnt completely to CO2 and H2O (no dissociation): 2327 K with the enthalpies
    /// of the NIST-JANAF tables (Chase 1998: the products' 802.3 kJ per mol of CH4, the
    /// lower heating value, heat 1 CO2 + 2 H2O + 7.52 N2 to the temperature where their
    /// tabulated H − H(298.15) adds up to it). The polynomials give it within 5 K. The
    /// equilibrium value, with dissociation, is about 100 K lower (2226 K; Turns 2012, ch. 2).
    #[test]
    fn adiabatic_flame_temperature_of_methane_air() {
        let (_, kin) = mixture("methane_1step", &["ch4", "o2", "co2", "h2o"]);
        let y = stoichiometric(&kin);
        let burnt = kin.burnt(&y);
        assert!(burnt[0] < 1e-15 && burnt[1] < 1e-12, "{burnt:?}");
        let t = kin.temperature(&burnt, kin.enthalpy(T_STANDARD, &y), 2000.0);
        assert!((t - 2327.0).abs() < 5.0, "T_ad {t}");
        // and the same from the thermo module's own routine
        let all: Vec<&Thermo> = kin.gases.iter().map(|g| if let GasThermo::Nasa(t) = g { *t } else { unreachable!() }).collect();
        let t2 = thermo::adiabatic_flame_temperature(&all, &y, T_STANDARD, &burnt);
        assert!((t - t2).abs() < 1e-6);
        // the two-step mechanism burns to CO2 as well when it runs forward to the end
        let (_, k2) = mixture("methane_2step", &["ch4", "o2", "co", "h2o", "co2"]);
        let mut y2 = vec![0.0; 6];
        let w = k2.molar_masses();
        y2[0] = y[0];
        y2[1] = y[1];
        y2[5] = y[4];
        let b2 = k2.burnt(&y2);
        assert!(b2[2] < 1e-12, "CO left: {}", b2[2]);
        let t3 = k2.temperature(&b2, k2.enthalpy(T_STANDARD, &y2), 2000.0);
        assert!((t3 - t).abs() < 1e-6, "{t3} {t}");
        assert!(w.iter().all(|w| *w > 0.0));
    }

    /// The perfectly stirred reactor's steady state satisfies its balances, burns more with a
    /// longer residence time, and goes out when it is too short.
    #[test]
    fn stirred_reactor() {
        let (_, kin) = mixture("methane_1step", &["ch4", "o2", "co2", "h2o"]);
        let y = stoichiometric(&kin);
        let p = 101_325.0;
        let (v, mdot) = (1e-4, 1e-3);
        let (xi, t, yb) = psr(&kin, p, &y, 300.0, v, mdot).unwrap();
        let mut q = vec![0.0];
        kin.rates(RateModel::FiniteRate, t, density(&kin, p, t, &yb), &yb, None, &mut q);
        assert!((xi - q[0] * v / mdot).abs() < 1e-9 * xi, "{xi}");
        assert!((kin.enthalpy(t, &yb) - kin.enthalpy(300.0, &y)).abs() < 1e-6);
        assert!(t > 1800.0 && t < 2330.0, "{t}");
        let (xi2, t2, _) = psr(&kin, p, &y, 300.0, 10.0 * v, mdot).unwrap();
        assert!(xi2 > xi && t2 > t);
        assert!(psr(&kin, p, &y, 300.0, 1e-9, mdot).is_none());
    }

    /// A cell solved with its own transport is the stirred reactor: started burning it finds
    /// the reactor's burning state, started cold it stays cold, held hot it lights; with two
    /// reactions it reaches a state that satisfies both balances and keeps the elements.
    #[test]
    fn cell_with_its_own_transport_is_a_stirred_reactor() {
        let (_, kin) = mixture("methane_1step", &["ch4", "o2", "co2", "h2o"]);
        let y = stoichiometric(&kin);
        let p = 101_325.0;
        let (v, mdot) = (1e-4, 1e-3);
        let (xi_exact, t_exact, _) = psr(&kin, p, &y, 300.0, v, mdot).unwrap();
        let h = kin.enthalpy(300.0, &y);
        let (mut yb, mut q) = (vec![0.0; 5], vec![0.0; 1]);
        let xi_max = y[0] / kin.w[0];
        let mut xi = vec![xi_max];
        let t = kin.stirred(RateModel::FiniteRate, &y, h, p, mdot / v, None, None, 2000.0, &mut xi, &mut yb, &mut q);
        assert!((xi[0] / xi_exact - 1.0).abs() < 1e-9 && (t - t_exact).abs() < 1e-6 * t_exact, "{xi:?} {t} against {xi_exact} {t_exact}");
        let mut xi = vec![0.0];
        let t = kin.stirred(RateModel::FiniteRate, &y, h, p, mdot / v, None, None, 300.0, &mut xi, &mut yb, &mut q);
        assert!(xi[0] < 1e-9 * xi_max && (t - 300.0).abs() < 1e-3, "{xi:?} {t}");
        let mut xi = vec![0.0];
        kin.stirred(RateModel::FiniteRate, &y, h, p, mdot / v, Some(2000.0), None, 300.0, &mut xi, &mut yb, &mut q);
        assert!(xi[0] > 0.5 * xi_max, "{xi:?}");
        // two reactions, the second reversible
        let (_, k2) = mixture("methane_2step", &["ch4", "o2", "co", "h2o", "co2"]);
        let mut y2 = vec![0.0; 6];
        (y2[0], y2[1], y2[5]) = (y[0], y[1], y[4]);
        let h2 = k2.enthalpy(300.0, &y2);
        let mut xi2 = vec![xi_max, 0.5 * xi_max];
        let (mut yb2, mut q2) = (vec![0.0; 6], vec![0.0; 2]);
        let t2 = k2.stirred(RateModel::FiniteRate, &y2, h2, p, mdot / v, None, None, 2000.0, &mut xi2, &mut yb2, &mut q2);
        for j in 0..2 {
            assert!((xi2[j] - q2[j] * v / mdot).abs() < 1e-6 * xi_max, "{j}: {xi2:?} {q2:?}");
        }
        let (z0, z1) = (k2.elements(&y2), k2.elements(&yb2));
        for e in 0..4 {
            assert!((z0[e] - z1[e]).abs() < 1e-14, "{e}: {} {}", z0[e], z1[e]);
        }
        assert!(t2 > 1500.0 && (k2.enthalpy(t2, &yb2) - h2).abs() < 1e-6 * h2.abs().max(1e3), "{t2}");
    }

    #[test]
    fn cut_off_and_eddy_dissipation() {
        let (_, mut kin) = mixture("methane_1step", &["ch4", "o2", "co2", "h2o"]);
        let y = [0.05, 0.2, 0.0, 0.0, 0.75];
        let mut q = vec![0.0];
        kin.cutoff = Some(600.0);
        kin.rates(RateModel::FiniteRate, 500.0, 0.7, &y, None, &mut q);
        assert_eq!(q[0], 0.0);
        // eddy dissipation needs products: none, no burning; with them, A ρ ε/k times the
        // scarcest reactant
        let e = Some(Eddies { k: 1.0, epsilon: 10.0 });
        kin.rates(RateModel::EddyDissipation, 300.0, 1.1, &y, e, &mut q);
        assert_eq!(q[0], 0.0);
        let y = [0.05, 0.2, 0.05, 0.04, 0.66];
        kin.rates(RateModel::EddyDissipation, 300.0, 1.1, &y, e, &mut q);
        let w = kin.molar_masses();
        let fuel = 0.05 / w[0];
        let ox = 0.2 / (2.0 * w[1]);
        let prod = 0.5 * 0.09 / (w[2] + 2.0 * w[3]);
        assert!((q[0] - 4.0 * 1.1 * 10.0 * fuel.min(ox).min(prod)).abs() < 1e-12 * q[0]);
        // the slower of the two: cold gas does not burn
        kin.cutoff = None;
        kin.rates(RateModel::FiniteRateEddyDissipation, 300.0, 1.1, &y, e, &mut q);
        assert!(q[0] < 1e-20);
    }
}
