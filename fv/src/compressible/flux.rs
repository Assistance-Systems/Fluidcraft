// SPDX-License-Identifier: AGPL-3.0-or-later
//! Approximate Riemann solvers: the flux of mass, momentum and energy through a face between two
//! gas states. Written from Toro (2009, ch. 10), Batten, Clarke, Lambert & Causon (1997), Liou
//! (1996) and Liou (2006).

use fluidcraft_case::gas::IdealGas;

use super::Prim;
use crate::V3;
use fluidcraft_mesh::geom::dot;

/// Conserved flux per unit face area: mass, momentum (x, y, z), energy.
pub type Flux5 = [f64; 5];

/// The flux function used on every face.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FluxScheme {
    /// HLLC: resolves contact surfaces and shear layers sharply. The default. Its energy
    /// flux is the mass flux times the upwind total enthalpy.
    #[default]
    Hllc,
    /// HLLE (Einfeldt's HLL): smears contacts but never shows the carbuncle on blunt bodies.
    Hlle,
    /// Rusanov (local Lax–Friedrichs): the most dissipative and the most robust.
    Rusanov,
    /// AUSM+-up (Liou 2006): splits the flux into a convected part and a pressure part. It keeps
    /// the total enthalpy of a steady flow exactly, so the temperature at a stagnation point is
    /// the free stream's total temperature, which the HLL family misses by a few per cent.
    AusmPlusUp,
}

/// Physical flux of a state through a face with unit normal `n`.
pub fn physical(gas: &IdealGas, w: &Prim, n: V3) -> Flux5 {
    let un = dot(w.u, n);
    let e = total_energy(gas, w);
    [
        w.rho * un,
        w.rho * w.u[0] * un + w.p * n[0],
        w.rho * w.u[1] * un + w.p * n[1],
        w.rho * w.u[2] * un + w.p * n[2],
        (e + w.p) * un,
    ]
}

/// Total energy per volume ρE.
pub fn total_energy(gas: &IdealGas, w: &Prim) -> f64 {
    w.p / (gas.gamma - 1.0) + 0.5 * w.rho * dot(w.u, w.u)
}

pub fn conserved(gas: &IdealGas, w: &Prim) -> Flux5 {
    [
        w.rho,
        w.rho * w.u[0],
        w.rho * w.u[1],
        w.rho * w.u[2],
        total_energy(gas, w),
    ]
}

fn sound(gas: &IdealGas, w: &Prim) -> f64 {
    (gas.gamma * w.p / w.rho).sqrt()
}

/// Wave-speed estimates of Einfeldt: the extreme of the one-sided and the Roe-averaged speeds.
fn einfeldt(gas: &IdealGas, l: &Prim, r: &Prim, n: V3) -> (f64, f64) {
    let (sl, sr) = (l.rho.sqrt(), r.rho.sqrt());
    let wsum = sl + sr;
    let u = [
        (sl * l.u[0] + sr * r.u[0]) / wsum,
        (sl * l.u[1] + sr * r.u[1]) / wsum,
        (sl * l.u[2] + sr * r.u[2]) / wsum,
    ];
    let hl = (total_energy(gas, l) + l.p) / l.rho;
    let hr = (total_energy(gas, r) + r.p) / r.rho;
    let h = (sl * hl + sr * hr) / wsum;
    let c = ((gas.gamma - 1.0) * (h - 0.5 * dot(u, u))).max(1e-300).sqrt();
    let un = dot(u, n);
    let (unl, unr) = (dot(l.u, n), dot(r.u, n));
    ((unl - sound(gas, l)).min(un - c), (unr + sound(gas, r)).max(un + c))
}

/// Flux through a face with unit normal `n` pointing from state `l` to state `r`.
pub fn flux(scheme: FluxScheme, gas: &IdealGas, l: &Prim, r: &Prim, n: V3) -> Flux5 {
    match scheme {
        FluxScheme::AusmPlusUp => ausm_plus_up(gas, l, r, n),
        FluxScheme::Rusanov => {
            let s = (dot(l.u, n).abs() + sound(gas, l)).max(dot(r.u, n).abs() + sound(gas, r));
            let (fl, fr) = (physical(gas, l, n), physical(gas, r, n));
            let (ul, ur) = (dissipated(gas, l), dissipated(gas, r));
            std::array::from_fn(|k| 0.5 * (fl[k] + fr[k]) - 0.5 * s * (ur[k] - ul[k]))
        }
        FluxScheme::Hlle => {
            let (sl, sr) = einfeldt(gas, l, r, n);
            if sl >= 0.0 {
                return physical(gas, l, n);
            }
            if sr <= 0.0 {
                return physical(gas, r, n);
            }
            let (fl, fr) = (physical(gas, l, n), physical(gas, r, n));
            let (ul, ur) = (dissipated(gas, l), dissipated(gas, r));
            std::array::from_fn(|k| (sr * fl[k] - sl * fr[k] + sl * sr * (ur[k] - ul[k])) / (sr - sl))
        }
        FluxScheme::Hllc => {
            let (sl, sr) = einfeldt(gas, l, r, n);
            if sl >= 0.0 {
                return physical(gas, l, n);
            }
            if sr <= 0.0 {
                return physical(gas, r, n);
            }
            let (unl, unr) = (dot(l.u, n), dot(r.u, n));
            let ml = l.rho * (sl - unl);
            let mr = r.rho * (sr - unr);
            // speed of the contact
            let sm = (r.p - l.p + ml * unl - mr * unr) / (ml - mr);
            let (k, s, un, m) = if sm >= 0.0 { (l, sl, unl, ml) } else { (r, sr, unr, mr) };
            let f = physical(gas, k, n);
            let u = conserved(gas, k);
            let factor = m / (s - sm);
            let e = u[4] / k.rho + (sm - un) * (sm + k.p / m);
            let star = [
                factor,
                factor * (k.u[0] + (sm - un) * n[0]),
                factor * (k.u[1] + (sm - un) * n[1]),
                factor * (k.u[2] + (sm - un) * n[2]),
                factor * e,
            ];
            let mut out: Flux5 = std::array::from_fn(|i| f[i] + s * (star[i] - u[i]));
            // energy as mass flux times the upwind total enthalpy (see `dissipated`)
            let h = if out[0] >= 0.0 {
                enthalpy(gas, l)
            } else {
                enthalpy(gas, r)
            };
            out[4] = out[0] * h;
            out
        }
    }
}

/// Total enthalpy per mass H = (ρE + p)/ρ.
pub fn enthalpy(gas: &IdealGas, w: &Prim) -> f64 {
    (total_energy(gas, w) + w.p) / w.rho
}

/// The variables the HLL and Rusanov dissipation acts on: the conserved ones, but with ρH in
/// place of ρE. When both sides have the same total enthalpy H, the energy flux is then H times
/// the mass flux, so a steady flow keeps the total enthalpy of its free stream exactly and the
/// temperature at a stagnation point is the total temperature. With ρE the dissipation adds a
/// pressure-difference term to the energy flux that heats stagnation regions by a few per
/// cent. The flux stays consistent and conservative either way.
fn dissipated(gas: &IdealGas, w: &Prim) -> Flux5 {
    let mut u = conserved(gas, w);
    u[4] += w.p;
    u
}

/// AUSM+-up of Liou (2006), for all speeds without preconditioning (f_a = 1), with the
/// interface speed of sound of AUSM+ (Liou 1996) that captures a stationary normal shock exactly.
fn ausm_plus_up(gas: &IdealGas, l: &Prim, r: &Prim, n: V3) -> Flux5 {
    const KP: f64 = 0.25;
    const KU: f64 = 0.75;
    const SIGMA: f64 = 1.0;
    const BETA: f64 = 1.0 / 8.0;
    const ALPHA: f64 = 3.0 / 16.0;
    let g = gas.gamma;
    let (ul, ur) = (dot(l.u, n), dot(r.u, n));
    let hl = (total_energy(gas, l) + l.p) / l.rho;
    let hr = (total_energy(gas, r) + r.p) / r.rho;
    // critical speeds of sound, and the interface speed of sound
    let cs_l = (2.0 * (g - 1.0) / (g + 1.0) * hl).sqrt();
    let cs_r = (2.0 * (g - 1.0) / (g + 1.0) * hr).sqrt();
    let c_l = cs_l * cs_l / cs_l.max(ul);
    let c_r = cs_r * cs_r / cs_r.max(-ur);
    let c = c_l.min(c_r);
    let (ml, mr) = (ul / c, ur / c);
    let mbar2 = 0.5 * (ul * ul + ur * ur) / (c * c);
    let rho = 0.5 * (l.rho + r.rho);
    let m1p = |m: f64| 0.5 * (m + m.abs());
    let m1m = |m: f64| 0.5 * (m - m.abs());
    let m2p = |m: f64| 0.25 * (m + 1.0) * (m + 1.0);
    let m2m = |m: f64| -0.25 * (m - 1.0) * (m - 1.0);
    let m4p = |m: f64| {
        if m.abs() >= 1.0 {
            m1p(m)
        } else {
            m2p(m) * (1.0 - 16.0 * BETA * m2m(m))
        }
    };
    let m4m = |m: f64| {
        if m.abs() >= 1.0 {
            m1m(m)
        } else {
            m2m(m) * (1.0 + 16.0 * BETA * m2p(m))
        }
    };
    let p5p = |m: f64| {
        if m.abs() >= 1.0 {
            m1p(m) / m
        } else {
            m2p(m) * ((2.0 - m) - 16.0 * ALPHA * m * m2m(m))
        }
    };
    let p5m = |m: f64| {
        if m.abs() >= 1.0 {
            m1m(m) / m
        } else {
            m2m(m) * ((-2.0 - m) + 16.0 * ALPHA * m * m2p(m))
        }
    };
    let mp = -KP * (1.0 - SIGMA * mbar2).max(0.0) * (r.p - l.p) / (rho * c * c);
    let m_half = m4p(ml) + m4m(mr) + mp;
    let (pl5, pr5) = (p5p(ml), p5m(mr));
    let pu = -KU * pl5 * pr5 * (l.rho + r.rho) * c * (ur - ul);
    let p_half = pl5 * l.p + pr5 * r.p + pu;
    let mdot = c * m_half * if m_half > 0.0 { l.rho } else { r.rho };
    let (k, h) = if mdot > 0.0 { (l, hl) } else { (r, hr) };
    [
        mdot,
        mdot * k.u[0] + p_half * n[0],
        mdot * k.u[1] + p_half * n[1],
        mdot * k.u[2] + p_half * n[2],
        mdot * h,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    const AIR: IdealGas = IdealGas::AIR;

    fn prim(rho: f64, u: f64, p: f64) -> Prim {
        Prim {
            rho,
            u: [u, 0.0, 0.0],
            p,
        }
    }

    #[test]
    fn every_scheme_is_consistent() {
        let w = Prim {
            rho: 1.2,
            u: [100.0, -30.0, 5.0],
            p: 1e5,
        };
        let n = [0.6, 0.8, 0.0];
        let f = physical(&AIR, &w, n);
        for s in [
            FluxScheme::Hllc,
            FluxScheme::Hlle,
            FluxScheme::Rusanov,
            FluxScheme::AusmPlusUp,
        ] {
            let g = flux(s, &AIR, &w, &w, n);
            for k in 0..5 {
                assert!(
                    (g[k] - f[k]).abs() <= 1e-9 * f[k].abs().max(1.0),
                    "{s:?} {k}: {} vs {}",
                    g[k],
                    f[k]
                );
            }
        }
    }

    #[test]
    fn every_scheme_keeps_the_total_enthalpy() {
        // two different states with the same total enthalpy, as on either side of a stationary
        // shock or along a stagnation streamline
        let l = Prim {
            rho: 1.3,
            u: [300.0, 40.0, -10.0],
            p: 1.0e5,
        };
        let h = enthalpy(&AIR, &l);
        let ur = [120.0, -20.0, 5.0];
        let pr = 1.8e5;
        // H = γ/(γ−1) p/ρ + |u|²/2 fixes ρ on the right
        let rho = AIR.gamma / (AIR.gamma - 1.0) * pr / (h - 0.5 * dot(ur, ur));
        let r = Prim { rho, u: ur, p: pr };
        assert!((enthalpy(&AIR, &r) / h - 1.0).abs() < 1e-12);
        for n in [[1.0, 0.0, 0.0], [0.6, -0.8, 0.0], [-1.0, 0.0, 0.0]] {
            for s in [
                FluxScheme::Hllc,
                FluxScheme::Hlle,
                FluxScheme::Rusanov,
                FluxScheme::AusmPlusUp,
            ] {
                let f = flux(s, &AIR, &l, &r, n);
                assert!(
                    (f[4] - h * f[0]).abs() <= 1e-9 * (h * f[0]).abs().max(1.0),
                    "{s:?} {n:?}: {} vs {}",
                    f[4],
                    h * f[0]
                );
            }
        }
    }

    #[test]
    fn hllc_keeps_a_contact_at_rest() {
        // a density jump at uniform pressure and zero velocity: no mass may cross
        let f = flux(
            FluxScheme::Hllc,
            &AIR,
            &prim(1.0, 0.0, 1e5),
            &prim(0.1, 0.0, 1e5),
            [1.0, 0.0, 0.0],
        );
        assert!(
            f[0].abs() < 1e-12 && (f[1] - 1e5).abs() < 1e-6 && f[4].abs() < 1e-6,
            "{f:?}"
        );
    }

    #[test]
    fn ausm_keeps_a_stationary_normal_shock() {
        // Rankine–Hugoniot states of a Mach 2 shock standing at the face: the flux is the same
        // on both sides, so the shock stays put
        let n1 = fluidcraft_case::gas::normal_shock(1.4, 2.0);
        let l = Prim {
            rho: 1.0,
            u: [2.0 * 1.4f64.sqrt(), 0.0, 0.0],
            p: 1.0,
        };
        let r = Prim {
            rho: n1.density_ratio,
            u: [2.0 * 1.4f64.sqrt() / n1.density_ratio, 0.0, 0.0],
            p: n1.pressure_ratio,
        };
        let f = flux(FluxScheme::AusmPlusUp, &AIR_UNIT, &l, &r, [1.0, 0.0, 0.0]);
        let (fl, fr) = (
            physical(&AIR_UNIT, &l, [1.0, 0.0, 0.0]),
            physical(&AIR_UNIT, &r, [1.0, 0.0, 0.0]),
        );
        for k in [0, 1, 4] {
            assert!((fl[k] - fr[k]).abs() < 1e-9 * fl[k].abs());
            assert!((f[k] - fl[k]).abs() < 1e-9 * fl[k].abs(), "{k}: {} vs {}", f[k], fl[k]);
        }
    }

    const AIR_UNIT: IdealGas = IdealGas {
        gamma: 1.4,
        gas_constant: 1.0,
    };

    #[test]
    fn supersonic_flow_takes_the_upwind_flux() {
        let l = prim(1.0, 1000.0, 1e5);
        let r = prim(0.5, 900.0, 0.5e5);
        for s in [FluxScheme::Hllc, FluxScheme::Hlle, FluxScheme::AusmPlusUp] {
            assert_eq!(
                flux(s, &AIR, &l, &r, [1.0, 0.0, 0.0]),
                physical(&AIR, &l, [1.0, 0.0, 0.0])
            );
        }
    }
}
