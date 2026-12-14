// SPDX-License-Identifier: AGPL-3.0-or-later
//! Liquid droplets in a gas: the Weber number, breakup (TAB and KH-RT), and heating and
//! evaporation of a droplet of one uniform temperature.
//!
//! Breakup
//! * TAB, O'Rourke and Amsden (1987), "The TAB method for numerical calculation of spray droplet
//!   breakup", SAE 872089: the distortion y of the droplet's equator (as a fraction of half its
//!   radius) obeys ÿ = C_F ρ_g U² / (C_b ρ_l r²) − C_k σ y / (ρ_l r³) − C_d μ_l ẏ / (ρ_l r²) with
//!   C_F = 1/3, C_k = 8, C_d = 5, C_b = 1/2, solved exactly over a step with the relative speed
//!   U held; the droplet breaks when y > 1, into droplets of Sauter radius
//!   r32 = r / (1 + 8K/20 + ρ_l r³ ẏ² (6K − 5) / (120 σ)), K = 10/3, which move apart at
//!   C_b r ẏ across the relative velocity. Below the critical Weber number 12 (from the rest
//!   state) it only oscillates.
//! * KH-RT, Reitz (1987), "Modeling atomization processes in high-pressure vaporizing sprays",
//!   Atomisation and Spray Technology 3, 309–337; Patterson and Reitz (1998), SAE 980131; Beale
//!   and Reitz (1999), Atomization and Sprays 9, 623–650: Kelvin–Helmholtz waves of wavelength Λ
//!   and growth rate Ω strip child droplets of radius B0 Λ off the parent, which shrinks as
//!   dr/dt = −(r − B0 Λ)/τ, τ = 3.726 B1 r / (Λ Ω); Rayleigh–Taylor waves of the decelerating
//!   droplet, of wavelength 2π C_RT / K_RT, shatter it into droplets of that size once they
//!   have grown for C_τ / Ω_RT, beyond the breakup length C_bl √(ρ_l/ρ_g) d₀, C_bl = B1/2.
//!   B0 = 0.61, B1 = 40, C_RT = 0.1, C_τ = 1.
//!
//! Heating and evaporation: Abramzon and Sirignano (1989), "Droplet vaporization model for
//! spray combustion calculations", Int. J. Heat Mass Transfer 32, 1605–1618, with the
//! Ranz–Marshall correlations (Ranz and Marshall 1952, "Evaporation from drops", Chem. Eng.
//! Prog. 48, 141–146 and 173–180) Nu₀ = 2 + 0.6 Re^½ Pr^⅓, Sh₀ = 2 + 0.6 Re^½ Sc^⅓:
//! * Spalding mass transfer number B_M = (Y_s − Y_∞)/(1 − Y_s), Y_s from the vapour pressure;
//! * film-corrected Sh* = 2 + (Sh₀ − 2)/F(B_M), Nu* = 2 + (Nu₀ − 2)/F(B_T),
//!   F(B) = (1 + B)^0.7 ln(1 + B)/B;
//! * evaporation rate ṁ = π d ρ_g D Sh* ln(1 + B_M);
//! * heat transfer number B_T = (1 + B_M)^φ − 1, φ = (c_p,v / c_p,g)(Sh*/Nu*)/Le, heat from the
//!   gas Q = ṁ c_p,v (T_∞ − T_s)/B_T; the droplet's temperature follows
//!   m c_l dT/dt = Q − ṁ L(T).
//!
//! Gas properties are taken at the 1/3 rule's reference temperature T_s + (T_∞ − T_s)/3 for
//! the vapour diffusivity; the gas density, viscosity, specific heat and conductivity are the
//! carrier's constant ones, and the vapour's specific heat is taken as the gas's.
//! At the boiling point (vapour pressure = gas pressure) the droplet stays at that temperature
//! and boils off at ṁ = π d (k/c_p) Nu₀ ln(1 + c_p (T_∞ − T_b)/L) (Spalding 1953; Kuo 2005,
//! "Principles of Combustion", 2nd ed., Wiley, Ch. 6).

use fluidcraft_case::droplets::{vapour_mass_fraction, Liquid};
use std::f64::consts::PI;

/// The gas around the droplets: its temperature and vapour per cell (or the same everywhere)
/// and its constant properties.
#[derive(Clone, Debug, PartialEq)]
pub struct GasField {
    /// Temperature per cell, K (None: `temperature` everywhere).
    pub temperatures: Option<Vec<f64>>,
    pub temperature: f64,
    /// Vapour mass fraction per cell, kg/kg (None: from `humidity`).
    pub vapour: Option<Vec<f64>>,
    /// Relative humidity where no vapour field is given (0 to 1).
    pub humidity: f64,
    /// Pa
    pub pressure: f64,
    /// J/(kg K)
    pub specific_heat: f64,
    /// W/(m K)
    pub conductivity: f64,
    /// kg/mol
    pub molar_mass: f64,
}

impl GasField {
    /// Still air at temperature `t` (K) and relative humidity `humidity`, at 101 325 Pa: specific
    /// heat 1007 J/(kg K) and conductivity 0.0263 W/(m K) of air at 300 K (Incropera et al. 2007,
    /// Table A.4).
    pub fn air(t: f64, humidity: f64) -> GasField {
        GasField {
            temperatures: None,
            temperature: t,
            vapour: None,
            humidity,
            pressure: fluidcraft_case::droplets::ATMOSPHERE,
            specific_heat: 1007.0,
            conductivity: 0.0263,
            molar_mass: fluidcraft_case::droplets::AIR_MOLAR_MASS,
        }
    }

    /// Gas temperature (K) and vapour mass fraction of `liquid` in cell `c`.
    pub fn at(&self, c: usize, liquid: &Liquid) -> (f64, f64) {
        let t = self.temperatures.as_ref().and_then(|v| v.get(c).copied()).filter(|t| t.is_finite() && *t > 0.0).unwrap_or(self.temperature);
        let y = match &self.vapour {
            Some(v) => v.get(c).copied().unwrap_or(0.0).clamp(0.0, 1.0),
            None => vapour_mass_fraction(self.humidity * liquid.vapour_pressure.at(t), self.pressure, liquid.molar_mass, self.molar_mass),
        };
        (t, y)
    }
}

/// Weber number of a droplet of diameter `d` at relative speed `slip`: ρ_g U² d / σ.
pub fn weber(rho_g: f64, slip: f64, d: f64, sigma: f64) -> f64 {
    rho_g * slip * slip * d / sigma.max(1e-300)
}

/// Mass of a droplet, kg.
pub fn droplet_mass(rho: f64, d: f64) -> f64 {
    rho * PI * d * d * d / 6.0
}

// ------------------------------------------------------------------ TAB

const TAB_CF: f64 = 1.0 / 3.0;
const TAB_CK: f64 = 8.0;
const TAB_CD: f64 = 5.0;
const TAB_CB: f64 = 0.5;
const TAB_K: f64 = 10.0 / 3.0;

/// What a TAB step gave when the droplet broke: the product droplets' (Sauter) diameter and the
/// speed they fly apart at, across the relative velocity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TabBreakup {
    pub d: f64,
    pub normal_speed: f64,
}

/// Advance the TAB distortion `y`, `ydot` of a droplet of diameter `d` over `h` seconds at
/// relative speed `slip`; Some when it breaks up (the state is then reset to rest).
#[allow(clippy::too_many_arguments)]
pub fn tab_step(y: &mut f64, ydot: &mut f64, d: f64, slip: f64, h: f64, rho_g: f64, liquid: &Liquid, rho_l: f64) -> Option<TabBreakup> {
    let r = 0.5 * d;
    let (sigma, mu) = (liquid.surface_tension, liquid.viscosity);
    let td = 2.0 * rho_l * r * r / (TAB_CD * mu);
    let w2 = TAB_CK * sigma / (rho_l * r * r * r) - 1.0 / (td * td);
    // the steady distortion C_F We_r / (C_k C_b), We_r on the radius
    let yeq = TAB_CF / (TAB_CK * TAB_CB) * rho_g * slip * slip * r / sigma;
    let (y0, v0) = (*y, *ydot);
    let a = y0 - yeq;
    let at = |t: f64| -> (f64, f64) {
        if w2 > 0.0 {
            let w = w2.sqrt();
            let b = (v0 + a / td) / w;
            let e = (-t / td).exp();
            let (c, s) = ((w * t).cos(), (w * t).sin());
            (yeq + e * (a * c + b * s), e * ((-a / td + b * w) * c + (-b / td - a * w) * s))
        } else {
            // overdamped (very viscous or tiny droplets): relaxes towards yeq
            let e = (-t / td).exp();
            (yeq + a * e, -a / td * e)
        }
    };
    // look for y > 1 within the step: sample finely enough to catch an oscillation's peak
    let n = if w2 > 0.0 { ((h * w2.sqrt() / (PI / 8.0)).ceil() as usize).clamp(1, 64) } else { 1 };
    for k in 1..=n {
        let t = h * k as f64 / n as f64;
        let (yk, vk) = at(t);
        if yk > 1.0 {
            let r32 = r / (1.0 + 8.0 * TAB_K / 20.0 + rho_l * r * r * r * vk * vk / sigma * (6.0 * TAB_K - 5.0) / 120.0);
            *y = 0.0;
            *ydot = 0.0;
            return Some(TabBreakup { d: (2.0 * r32).min(d), normal_speed: TAB_CB * r * vk.abs() });
        }
    }
    let (yh, vh) = at(h);
    *y = yh;
    *ydot = vh;
    None
}

// ------------------------------------------------------------------ KH-RT

/// Kelvin–Helmholtz wavelength Λ (m) and growth rate Ω (1/s) of a droplet of radius `a`
/// (Reitz 1987, fitted to the dispersion relation).
pub fn kh_wave(a: f64, slip: f64, rho_g: f64, rho_l: f64, liquid: &Liquid) -> (f64, f64) {
    let sigma = liquid.surface_tension;
    let we_g = rho_g * slip * slip * a / sigma;
    let we_l = rho_l * slip * slip * a / sigma;
    let re_l = rho_l * slip * a / liquid.viscosity;
    let z = we_l.sqrt() / re_l.max(1e-300);
    let t = z * we_g.sqrt();
    let lambda = 9.02 * a * (1.0 + 0.45 * z.sqrt()) * (1.0 + 0.4 * t.powf(0.7)) / (1.0 + 0.87 * we_g.powf(1.67)).powf(0.6);
    let omega = (0.34 + 0.38 * we_g.powf(1.5)) / ((1.0 + z) * (1.0 + 1.4 * t.powf(0.6))) * (sigma / (rho_l * a * a * a)).sqrt();
    (lambda, omega)
}

/// The breakup length of a KH-RT spray, m: L_b = C_bl √(ρ_l/ρ_g) d₀ with C_bl = B1/2 (Beale and
/// Reitz 1999, after Taylor's intact-core length), d₀ the injected diameter. Within it only KH
/// stripping acts; RT shattering starts beyond it.
pub fn breakup_length(b1: f64, d0: f64, rho_l: f64, rho_g: f64) -> f64 {
    0.5 * b1 * (rho_l / rho_g.max(1e-300)).sqrt() * d0
}

/// What a KH-RT step did to a droplet.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct KhRtStep {
    /// The droplet's new diameter, m.
    pub d: f64,
    /// Diameter of the droplets stripped off (KH), m, when any were.
    pub child: Option<f64>,
    /// The droplet shattered (RT) into droplets of diameter `d`.
    pub shattered: bool,
}

/// Advance a droplet of diameter `d` over `h` seconds by KH stripping and RT shattering, at
/// relative speed `slip` and deceleration `decel` (m/s²); `rt_time` is how long RT waves have
/// grown on it.
#[allow(clippy::too_many_arguments)]
pub fn kh_rt_step(d: f64, slip: f64, decel: f64, h: f64, rt_time: &mut f64, rho_g: f64, rho_l: f64, liquid: &Liquid, b1: f64, c_rt: f64) -> KhRtStep {
    let mut out = KhRtStep { d, ..Default::default() };
    if !(slip > 0.0 && d > 0.0) {
        return out;
    }
    let a = 0.5 * d;
    let sigma = liquid.surface_tension;
    // Rayleigh–Taylor: waves on the front of the decelerating droplet
    let g = decel.max(0.0) * (rho_l - rho_g);
    if g > 0.0 {
        let k_rt = (g / (3.0 * sigma)).sqrt();
        let w_rt = (2.0 / (3.0 * 3f64.sqrt() * sigma) * g.powf(1.5) / (rho_l + rho_g)).sqrt();
        let lambda = 2.0 * PI * c_rt / k_rt;
        if lambda < d {
            *rt_time += h;
            if *rt_time >= fluidcraft_case::droplets::Breakup::C_TAU / w_rt {
                *rt_time = 0.0;
                out.d = lambda;
                out.shattered = true;
                return out;
            }
        } else {
            *rt_time = 0.0;
        }
    }
    // Kelvin–Helmholtz stripping towards the stable radius B0 Λ
    let (lambda, omega) = kh_wave(a, slip, rho_g, rho_l, liquid);
    let rc = fluidcraft_case::droplets::Breakup::B0 * lambda;
    if rc < a && omega > 0.0 {
        let tau = 3.726 * b1 * a / (lambda * omega);
        let a_new = rc + (a - rc) * (-h / tau).exp();
        out.d = 2.0 * a_new;
        out.child = Some(2.0 * rc);
    }
    out
}

// ------------------------------------------------------------------ heating and evaporation

/// What heating and evaporation did to one droplet over a step.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Exchange {
    /// Mass evaporated, kg.
    pub evaporated: f64,
    /// Heat taken from the gas, J.
    pub heat: f64,
    /// The droplet has evaporated completely.
    pub gone: bool,
}

/// The temperature at which `liquid` boils at pressure `p`, K.
pub fn boiling_point(liquid: &Liquid, p: f64) -> f64 {
    let (mut lo, mut hi) = (150.0, liquid.critical_temperature);
    if liquid.vapour_pressure.at(hi) < p {
        return hi;
    }
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if liquid.vapour_pressure.at(mid) < p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn film_factor(b: f64) -> f64 {
    if b < 1e-8 {
        1.0
    } else {
        (1.0 + b).powf(0.7) * (1.0 + b).ln() / b
    }
}

/// The surroundings of an evaporating droplet.
#[derive(Clone, Copy, Debug)]
pub struct Film<'a> {
    pub liquid: &'a Liquid,
    /// Liquid density, kg/m³.
    pub rho_l: f64,
    /// Gas density (kg/m³) and viscosity (Pa s).
    pub rho_g: f64,
    pub mu_g: f64,
    pub gas: &'a GasField,
    /// Gas temperature (K) and vapour mass fraction where the droplet is.
    pub t_gas: f64,
    pub y_gas: f64,
    /// Boiling point at the gas pressure, K.
    pub t_boil: f64,
    /// Abramzon–Sirignano film corrections on.
    pub film: bool,
}

impl Film<'_> {
    /// Evaporation rate (kg/s) and heat from the gas (W) of a droplet of diameter `d` at
    /// temperature `t` and relative speed `slip`.
    pub fn rates(&self, d: f64, t: f64, slip: f64) -> (f64, f64) {
        let g = self.gas;
        let (cp, k) = (g.specific_heat, g.conductivity);
        let re = self.rho_g * slip * d / self.mu_g;
        let pr = self.mu_g * cp / k;
        let nu0 = 2.0 + 0.6 * re.sqrt() * pr.cbrt();
        let lat = self.liquid.latent_heat_at(t.min(self.t_boil));
        if t >= self.t_boil - 1e-9 {
            // boiling: the heat from the gas boils the liquid off at the boiling point
            let b = (cp * (self.t_gas - self.t_boil) / lat).max(0.0);
            let m = PI * d * k / cp * nu0 * (1.0 + b).ln();
            return (m, m * lat);
        }
        let t_ref = t + (self.t_gas - t) / 3.0;
        let dv = self.liquid.diffusivity_at(t_ref, g.pressure);
        let sc = self.mu_g / (self.rho_g * dv);
        let le = k / (self.rho_g * cp * dv);
        let sh0 = 2.0 + 0.6 * re.sqrt() * sc.cbrt();
        let ys = vapour_mass_fraction(self.liquid.vapour_pressure.at(t), g.pressure, self.liquid.molar_mass, g.molar_mass).min(0.999);
        let bm = ((ys - self.y_gas) / (1.0 - ys)).max(0.0);
        if !self.film {
            let m = PI * d * self.rho_g * dv * sh0 * (1.0 + bm).ln();
            return (m, PI * d * k * nu0 * (self.t_gas - t));
        }
        let sh = 2.0 + (sh0 - 2.0) / film_factor(bm);
        let m = PI * d * self.rho_g * dv * sh * (1.0 + bm).ln();
        // B_T and Nu* depend on each other: a few fixed-point passes
        let mut nu = nu0;
        let mut bt = bm;
        for _ in 0..6 {
            let phi = sh / nu / le;
            bt = (1.0 + bm).powf(phi) - 1.0;
            nu = 2.0 + (nu0 - 2.0) / film_factor(bt);
        }
        let q = if bt > 1e-10 { m * cp * (self.t_gas - t) / bt } else { PI * d * k * nu * (self.t_gas - t) };
        (m, q)
    }

    /// Heat and evaporate a droplet of diameter `d` and temperature `t` over `h` seconds at
    /// relative speed `slip`: sub-steps no longer than a fifth of its heating time and a twentieth
    /// of its evaporation time, the temperature advanced linearly implicitly.
    pub fn advance(&self, d: &mut f64, t: &mut f64, slip: f64, h: f64) -> Exchange {
        let mut ex = Exchange::default();
        let c_l = self.liquid.specific_heat;
        let mut left = h;
        let mut guard = 0;
        while left > 0.0 && guard < 100_000 {
            guard += 1;
            let m = droplet_mass(self.rho_l, *d);
            if *d < 1e-8 || m <= 0.0 {
                ex.evaporated += m.max(0.0);
                ex.gone = true;
                *d = 0.0;
                return ex;
            }
            let (md, q) = self.rates(*d, *t, slip);
            let k = self.gas.conductivity;
            let tau_t = m * c_l / (PI * *d * k * 2.0);
            let mut dt = left.min(0.2 * tau_t);
            if md > 0.0 {
                dt = dt.min(0.05 * m / md);
            }
            if md > 0.0 && m <= md * dt * 1.0001 {
                // the last of it
                ex.evaporated += m;
                ex.heat += q * m / md;
                ex.gone = true;
                *d = 0.0;
                return ex;
            }
            // dT/dt = f(T), advanced with its slope: T += dt f / (1 − dt f')
            let f = |tt: f64| {
                let (mm, qq) = self.rates(*d, tt, slip);
                (qq - mm * self.liquid.latent_heat_at(tt.min(self.t_boil))) / (m * c_l)
            };
            let f0 = (q - md * self.liquid.latent_heat_at(t.min(self.t_boil))) / (m * c_l);
            let eps = 1e-4 * t.abs().max(1.0);
            let df = if *t + eps < self.t_boil { (f(*t + eps) - f0) / eps } else { 0.0 };
            let dtemp = dt * f0 / (1.0 - dt * df.min(0.0));
            *t = (*t + dtemp).min(self.t_boil).max(1.0);
            let m_new = (m - md * dt).max(0.0);
            *d = (6.0 * m_new / (PI * self.rho_l)).cbrt();
            ex.evaporated += md * dt;
            ex.heat += q * dt;
            left -= dt;
        }
        ex
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const RHO_AIR: f64 = 1.2;
    const MU_AIR: f64 = 1.8e-5;

    #[test]
    fn tab_oscillates_below_and_breaks_above_the_critical_weber_number() {
        let w = Liquid::water();
        let d = 1e-3;
        let speed = |we: f64| (we * w.surface_tension / (RHO_AIR * d)).sqrt();
        // We = 8 (< 12): oscillates about We_r/12 = 1/3, overshoots to about 2/3, never breaks
        let (mut y, mut yd) = (0.0, 0.0);
        let mut most: f64 = 0.0;
        for _ in 0..2000 {
            assert!(tab_step(&mut y, &mut yd, d, speed(8.0), 2e-5, RHO_AIR, &w, 998.0).is_none());
            most = most.max(y);
        }
        assert!((most - 2.0 / 3.0).abs() < 0.03, "{most}");
        // ... and comes to rest at the steady distortion
        for _ in 0..200_000 {
            tab_step(&mut y, &mut yd, d, speed(8.0), 2e-5, RHO_AIR, &w, 998.0);
        }
        assert!((y - 1.0 / 3.0).abs() < 1e-3, "{y}");
        // We = 20: breaks within the first oscillation, into smaller droplets
        let (mut y, mut yd) = (0.0, 0.0);
        let mut broke = None;
        for k in 0..2000 {
            if let Some(b) = tab_step(&mut y, &mut yd, d, speed(20.0), 2e-5, RHO_AIR, &w, 998.0) {
                broke = Some((k, b));
                break;
            }
        }
        let (k, b) = broke.expect("breaks above We 12");
        assert!(b.d < d && b.d > 0.1 * d && b.normal_speed > 0.0, "{b:?}");
        // the period of the undamped oscillation is 2π/ω, ω² = 8σ/(ρ_l r³): it breaks before half of it
        let period = 2.0 * PI / (8.0 * w.surface_tension / (998.0 * (0.5 * d).powi(3))).sqrt();
        assert!((k as f64 * 2e-5) < 0.5 * period, "{k}");
    }

    #[test]
    fn kh_rt_strips_towards_the_stable_size() {
        let w = Liquid::water();
        let (d, slip) = (200e-6, 150.0);
        let mut rt = 0.0;
        let s = kh_rt_step(d, slip, 0.0, 1e-5, &mut rt, RHO_AIR, 998.0, &w, 40.0, 0.1);
        let child = s.child.expect("strips at We 74");
        assert!(child < s.d && s.d < d, "{s:?}");
        // RT: a strong deceleration shatters it after C_τ/Ω_RT
        let mut rt = 0.0;
        let mut shattered = false;
        for _ in 0..1000 {
            let s = kh_rt_step(d, 1.0, 5e5, 1e-6, &mut rt, RHO_AIR, 998.0, &w, 40.0, 0.1);
            if s.shattered {
                assert!(s.d < d);
                shattered = true;
                break;
            }
        }
        assert!(shattered);
    }

    fn film<'a>(w: &'a Liquid, gas: &'a GasField, t_gas: f64, y_gas: f64) -> Film<'a> {
        Film { liquid: w, rho_l: 998.0, rho_g: RHO_AIR, mu_g: MU_AIR, gas, t_gas, y_gas, t_boil: boiling_point(w, gas.pressure), film: true }
    }

    /// A water droplet in still, dry, hot air: after it has warmed to its equilibrium
    /// temperature its d² falls linearly at K = 8 ρ_g D ln(1 + B_M) / ρ_l (the d² law).
    #[test]
    fn d_squared_law_in_still_hot_air() {
        let w = Liquid::water();
        let gas = GasField::air(500.0, 0.0);
        let f = film(&w, &gas, 500.0, 0.0);
        let (mut d, mut t) = (200e-6, 293.15);
        // warm up (many times its heating time, shortened by the evaporative cooling)
        f.advance(&mut d, &mut t, 0.0, 0.7);
        let (d1, t1) = (d, t);
        f.advance(&mut d, &mut t, 0.0, 0.2);
        let slope = (d1 * d1 - d * d) / 0.2;
        assert!((t - t1).abs() < 0.02, "{t1} {t}");
        let ys = vapour_mass_fraction(w.vapour_pressure.at(t), gas.pressure, w.molar_mass, gas.molar_mass);
        let bm = ys / (1.0 - ys);
        let dv = w.diffusivity_at(t + (500.0 - t) / 3.0, gas.pressure);
        let k = 8.0 * RHO_AIR * dv * (1.0 + bm).ln() / 998.0;
        assert!((slope / k - 1.0).abs() < 0.01, "{slope} vs {k}");
        // the droplet stays well below boiling
        assert!(t > 300.0 && t < 340.0, "{t}");
    }

    /// With the Lewis number 1 a droplet in air of 20 °C and 50 % humidity settles at the
    /// wet-bulb temperature, 13.7 °C (Stull 2011, J. Appl. Meteor. Climatol. 50, 2267–2269,
    /// and psychrometric tables).
    #[test]
    fn wet_bulb_temperature() {
        let mut w = Liquid::water();
        let gas = GasField::air(293.15, 0.5);
        // Le = k / (ρ c_p D) = 1 at the reference temperature
        w.diffusivity = gas.conductivity / (RHO_AIR * gas.specific_heat) / (290.0f64 / 298.15).powf(1.75);
        let (_, y) = gas.at(0, &w);
        let f = film(&w, &gas, 293.15, y);
        let (mut d, mut t) = (50e-6, 293.15);
        f.advance(&mut d, &mut t, 0.0, 0.5);
        let tc = t - 273.15;
        assert!((tc - 13.7).abs() < 0.5, "{tc}");
    }

    #[test]
    fn boiling_point_of_water() {
        let w = Liquid::water();
        assert!((boiling_point(&w, 101_325.0) - 373.124).abs() < 0.01);
    }
}
