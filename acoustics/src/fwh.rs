// SPDX-License-Identifier: AGPL-3.0-or-later
//! The Ffowcs Williams–Hawkings equation (Ffowcs Williams & Hawkings 1969, "Sound generation by
//! turbulence and surfaces in arbitrary motion", Phil. Trans. R. Soc. Lond. A 264, 321–342)
//! solved in Farassat's formulation 1A (Farassat 2007, NASA/TM-2007-214853, "Derivation of
//! formulations 1 and 1A of Farassat"; Brentner & Farassat 2003, Prog. Aerosp. Sci. 39, 83–120,
//! eqs. for p'_T and p'_L), with the quadrupoles outside the surface neglected:
//!
//! ```text
//! 4π p'_T(x,t) = ∫ [ Q̇ / (r (1−M_r)²) ]_ret dS + ∫ [ Q (r Ṁ_r + c (M_r − M²)) / (r² (1−M_r)³) ]_ret dS
//! 4π p'_L(x,t) = 1/c ∫ [ L̇_r / (r (1−M_r)²) ]_ret dS + ∫ [ (L_r − L_M) / (r² (1−M_r)²) ]_ret dS
//!              + 1/c ∫ [ L_r (r Ṁ_r + c (M_r − M²)) / (r² (1−M_r)³) ]_ret dS
//! ```
//!
//! with, on a permeable ("porous") surface (Di Francescantonio 1997, J. Sound Vib. 202, 491–509;
//! Brentner & Farassat 1998, AIAA J. 36, 1379–1386):
//! `Q = ρ₀ U_n = ρ₀ v_n + ρ (u_n − v_n)` and `L_i = p' n_i + ρ u_i (u_n − v_n)` (viscous stress
//! left out), where u is the fluid's velocity, v the surface's, n the unit normal into the
//! fluid, M = v/c, r the distance from the source point at emission to the receiver at
//! reception, r̂ its direction, `M_r = M·r̂`, `L_r = L·r̂`, `L_M = L·M`, and dots derivatives in
//! source time τ following the panel. On a solid wall u = v, so `Q = ρ₀ v_n` (thickness noise
//! only when the wall moves) and `L_i = p' n_i` (loading noise).
//!
//! **Advanced time.** The integrals are evaluated the source-time-dominant way (Casalino 2003,
//! "An advanced time approach for acoustic analogy predictions", J. Sound Vib. 261, 583–612):
//! every panel's contribution at every recorded source time τ is sent forward to the time `t`
//! it reaches the receiver, then all panels' contributions are interpolated (cubic Lagrange) to
//! one reception-time grid and added. No retarded-time equation is solved, so moving and rotating
//! surfaces cost the same as fixed ones. The receiver signal covers the reception times every
//! panel reaches.
//!
//! **Wind tunnel.** When the far field moves at a uniform velocity U past the frame the data is
//! given in (an inlet stream past a body at rest), the formulation runs in the frame of the still
//! fluid (a Galilean change of frame): there the surfaces move at v − U and the receivers, which
//! keep their place relative to the body, at −U. The delay Δ = t − τ then solves
//! `|r₀ − U Δ| = c Δ` with r₀ from the source point to the receiver, a quadratic with one
//! positive root (subsonic U).

use rayon::prelude::*;

pub type V3 = [f64; 3];

#[inline]
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// The far field's fluid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Medium {
    /// Speed of sound c₀, m/s.
    pub c0: f64,
    /// Density ρ₀, kg/m³.
    pub rho0: f64,
    /// Velocity of the fluid far away relative to the frame the surfaces and receivers are given
    /// in (a wind tunnel's stream), m/s; zero in still fluid.
    pub flow: V3,
}

impl Medium {
    pub fn still(c0: f64, rho0: f64) -> Medium {
        Medium { c0, rho0, flow: [0.0; 3] }
    }

    /// The time sound takes from the source point `y` to the receiver `x` (both in the frame of
    /// the data; the receiver keeps its place there), s.
    pub fn delay(&self, x: V3, y: V3) -> f64 {
        let r0 = sub(x, y);
        let u = self.flow;
        let uu = dot(u, u);
        let c2 = self.c0 * self.c0;
        if uu == 0.0 {
            return dot(r0, r0).sqrt() / self.c0;
        }
        let b = dot(r0, u);
        (-b + (b * b + (c2 - uu) * dot(r0, r0)).sqrt()) / (c2 - uu)
    }
}

/// One panel's history over the source times: where it is and how it moves, and the flow on it,
/// all in the frame of the data.
#[derive(Clone, Debug, Default)]
pub struct History {
    /// Panel area, m².
    pub area: f64,
    /// Centre, unit normal into the fluid, velocity and acceleration at each source time.
    pub y: Vec<V3>,
    pub n: Vec<V3>,
    pub v: Vec<V3>,
    pub a: Vec<V3>,
    /// The fluid's density (kg/m³), velocity (m/s) and pressure above the far field's (Pa).
    pub rho: Vec<f64>,
    pub u: Vec<V3>,
    pub p: Vec<f64>,
}

impl History {
    fn resize(&mut self, k: usize) {
        for v in [&mut self.y, &mut self.n, &mut self.v, &mut self.a, &mut self.u] {
            v.resize(k, [0.0; 3]);
        }
        self.rho.resize(k, 0.0);
        self.p.resize(k, 0.0);
    }
}

/// What formulation 1A needs from a surface.
pub trait Panels: Sync {
    fn count(&self) -> usize;
    /// The source times τ_k, s, evenly spaced and increasing.
    fn times(&self) -> &[f64];
    /// Panel `j`'s centre at source time `k` (frame of the data).
    fn position(&self, j: usize, k: usize) -> V3;
    /// Panel `j`'s whole history, the fluid density filled in from the pressure (ρ₀ + p'/c₀²)
    /// where the record has none.
    fn history(&self, j: usize, m: &Medium, h: &mut History);
}

/// How a surface's panels move, in the frame of the data.
#[derive(Clone, Debug, PartialEq)]
pub enum Motion {
    /// At rest.
    Fixed,
    /// Rigid rotation at the angular velocity `omega` (rad/s, its direction the axis) about
    /// `origin`; the panels' centres and normals are those at time 0.
    Rotating { origin: V3, omega: V3 },
    /// Uniform translation at `velocity` (m/s); centres at time 0.
    Translating { velocity: V3 },
    /// Centres and unit normals at every source time, index `k · panels + j` (a moving mesh);
    /// velocity and acceleration by central differences in time.
    Sampled { centre: Vec<V3>, normal: Vec<[f32; 3]> },
}

/// The flow on a surface's panels at every source time, index `k · panels + j`.
#[derive(Clone, Debug, PartialEq)]
pub enum Flow {
    /// Solid walls: the pressure (Pa, plus [`Surface::p_shift`]); the fluid moves with the wall.
    Walls { p: Vec<f32> },
    /// A permeable surface: the density minus ρ₀ (None: from the pressure, ρ' = p'/c₀²), the
    /// fluid's velocity (frame of the data) and the pressure (Pa, plus [`Surface::p_shift`]).
    Permeable { rho: Option<Vec<f32>>, u: Vec<[f32; 3]>, p: Vec<f32> },
}

/// A recorded source surface.
#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    pub times: Vec<f64>,
    /// Panel areas (m²), centres (m) and unit normals into the fluid, at rest or at time 0.
    pub area: Vec<f64>,
    pub centre: Vec<V3>,
    pub normal: Vec<V3>,
    pub motion: Motion,
    pub flow: Flow,
    /// Added to the recorded pressures to give the pressure above the far field's, Pa.
    pub p_shift: f64,
    /// Added to the recorded velocities (frame of the data), m/s: the record keeps the
    /// velocity's departure from a mean, so that single precision keeps the small acoustic
    /// part of a fast stream.
    pub u_shift: V3,
}

/// Rodrigues' rotation of `x` by the angle |w| about the axis w.
fn rotate(w: V3, x: V3) -> V3 {
    let th = dot(w, w).sqrt();
    if th == 0.0 {
        return x;
    }
    let k = scale(w, 1.0 / th);
    let (s, c) = th.sin_cos();
    add(add(scale(x, c), scale(cross(k, x), s)), scale(k, dot(k, x) * (1.0 - c)))
}

/// Central differences of `f` in time with step `dt`: fourth order inside, second order next to
/// the ends, first order at the ends.
fn derivative<const N: usize>(f: &[[f64; N]], dt: f64, out: &mut Vec<[f64; N]>) {
    let k = f.len();
    out.clear();
    out.resize(k, [0.0; N]);
    if k < 2 {
        return;
    }
    for i in 0..k {
        out[i] = std::array::from_fn(|c| {
            if i >= 2 && i + 2 < k {
                (f[i - 2][c] - 8.0 * f[i - 1][c] + 8.0 * f[i + 1][c] - f[i + 2][c]) / (12.0 * dt)
            } else if i >= 1 && i + 1 < k {
                (f[i + 1][c] - f[i - 1][c]) / (2.0 * dt)
            } else if i == 0 {
                (f[1][c] - f[0][c]) / dt
            } else {
                (f[k - 1][c] - f[k - 2][c]) / dt
            }
        });
    }
}

impl Panels for Surface {
    fn count(&self) -> usize {
        self.area.len()
    }

    fn times(&self) -> &[f64] {
        &self.times
    }

    fn position(&self, j: usize, k: usize) -> V3 {
        let t = self.times[k];
        match &self.motion {
            Motion::Fixed => self.centre[j],
            Motion::Rotating { origin, omega } => add(*origin, rotate(scale(*omega, t), sub(self.centre[j], *origin))),
            Motion::Translating { velocity } => add(self.centre[j], scale(*velocity, t)),
            Motion::Sampled { centre, .. } => centre[k * self.count() + j],
        }
    }

    fn history(&self, j: usize, m: &Medium, h: &mut History) {
        let (kn, n) = (self.times.len(), self.count());
        h.resize(kn);
        h.area = self.area[j];
        match &self.motion {
            Motion::Fixed => {
                for k in 0..kn {
                    (h.y[k], h.n[k], h.v[k], h.a[k]) = (self.centre[j], self.normal[j], [0.0; 3], [0.0; 3]);
                }
            }
            Motion::Rotating { origin, omega } => {
                for k in 0..kn {
                    let rot = scale(*omega, self.times[k]);
                    let arm = rotate(rot, sub(self.centre[j], *origin));
                    h.y[k] = add(*origin, arm);
                    h.n[k] = rotate(rot, self.normal[j]);
                    h.v[k] = cross(*omega, arm);
                    h.a[k] = cross(*omega, h.v[k]);
                }
            }
            Motion::Translating { velocity } => {
                for k in 0..kn {
                    (h.y[k], h.n[k], h.v[k], h.a[k]) = (add(self.centre[j], scale(*velocity, self.times[k])), self.normal[j], *velocity, [0.0; 3]);
                }
            }
            Motion::Sampled { centre, normal } => {
                for k in 0..kn {
                    h.y[k] = centre[k * n + j];
                    h.n[k] = normal[k * n + j].map(f64::from);
                }
                let dt = step(&self.times);
                let mut v = vec![];
                derivative(&h.y, dt, &mut v);
                let mut a = vec![];
                derivative(&v, dt, &mut a);
                h.v.copy_from_slice(&v);
                h.a.copy_from_slice(&a);
            }
        }
        let c2 = m.c0 * m.c0;
        match &self.flow {
            Flow::Walls { p } => {
                for k in 0..kn {
                    h.p[k] = p[k * n + j] as f64 + self.p_shift;
                    h.u[k] = h.v[k];
                    h.rho[k] = m.rho0;
                }
            }
            Flow::Permeable { rho, u, p } => {
                for k in 0..kn {
                    let i = k * n + j;
                    h.p[k] = p[i] as f64 + self.p_shift;
                    h.u[k] = add(u[i].map(f64::from), self.u_shift);
                    h.rho[k] = m.rho0 + rho.as_ref().map_or(h.p[k] / c2, |r| r[i] as f64);
                }
            }
        }
    }
}

/// The source-time step of evenly spaced times.
fn step(t: &[f64]) -> f64 {
    if t.len() < 2 {
        return 1.0;
    }
    (t[t.len() - 1] - t[0]) / (t.len() - 1) as f64
}

/// Whether `t` is evenly spaced to within 0.1 % of its step.
pub fn evenly_spaced(t: &[f64]) -> bool {
    let dt = step(t);
    dt > 0.0 && t.windows(2).all(|w| ((w[1] - w[0]) - dt).abs() <= 1e-3 * dt)
}

/// The sound at one receiver.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Signal {
    /// Reception time of the first sample and the spacing, s.
    pub t0: f64,
    pub dt: f64,
    /// Acoustic pressure, Pa, and its thickness and loading parts.
    pub p: Vec<f64>,
    pub thickness: Vec<f64>,
    pub loading: Vec<f64>,
}

impl Signal {
    pub fn len(&self) -> usize {
        self.p.len()
    }
    pub fn is_empty(&self) -> bool {
        self.p.is_empty()
    }
    pub fn time(&self, i: usize) -> f64 {
        self.t0 + i as f64 * self.dt
    }
}

/// Samples kept free at each end of the record: the time derivatives need two neighbours on
/// each side for fourth order, and the cubic interpolation one more.
const EDGE: usize = 2;

/// Cubic Lagrange interpolation through four points (t[i], v[i]) at `t`.
#[inline]
fn lagrange4(ts: &[f64], vs: &[f64], t: f64) -> f64 {
    let mut s = 0.0;
    for m in 0..4 {
        let mut w = 1.0;
        for l in 0..4 {
            if l != m {
                w *= (t - ts[l]) / (ts[m] - ts[l]);
            }
        }
        s += w * vs[m];
    }
    s
}

/// The acoustic pressure at each receiver (frame of the data; with a moving far field they keep
/// their place in that frame) from the surface's panels by formulation 1A. Errors: too few
/// samples, uneven sampling, a supersonic panel or mean flow, or a record too short for the
/// sound of every panel to reach a receiver at the same time.
pub fn solve(surface: &dyn Panels, m: &Medium, receivers: &[V3]) -> Result<Vec<Signal>, String> {
    let times = surface.times();
    let kn = times.len();
    if kn < 2 * EDGE + 4 {
        return Err(format!("the record holds {kn} samples; the far field needs at least {}", 2 * EDGE + 4));
    }
    if !evenly_spaced(times) {
        return Err("the record's samples are not evenly spaced in time".into());
    }
    if !(m.c0.is_finite() && m.c0 > 0.0 && m.rho0.is_finite() && m.rho0 > 0.0) {
        return Err("the speed of sound and the density of the far field must be above zero".into());
    }
    if dot(m.flow, m.flow).sqrt() >= m.c0 {
        return Err("the far field's flow must be slower than sound".into());
    }
    let np = surface.count();
    if np == 0 {
        return Err("the surface has no panels".into());
    }
    let dtau = step(times);
    // the reception window of each receiver: what every panel reaches
    let (k_lo, k_hi) = (EDGE, kn - 1 - EDGE);
    let windows: Vec<(f64, f64)> = receivers
        .iter()
        .map(|x| {
            (0..np)
                .into_par_iter()
                .map(|j| (times[k_lo] + m.delay(*x, surface.position(j, k_lo)), times[k_hi] + m.delay(*x, surface.position(j, k_hi))))
                .reduce(|| (f64::NEG_INFINITY, f64::INFINITY), |a, b| (a.0.max(b.0), a.1.min(b.1)))
        })
        .collect();
    let grids: Vec<(f64, usize)> = windows.iter().map(|(a, b)| (*a, if b > a { ((b - a) / dtau).floor() as usize + 1 } else { 0 })).collect();
    if let Some(i) = grids.iter().position(|g| g.1 < 2) {
        return Err(format!(
            "receiver {} hears no time all panels reach: the record ({:.4} s) is shorter than the time sound takes across the surface towards it",
            i + 1,
            times[kn - 1] - times[0]
        ));
    }
    let zero = || grids.iter().map(|(_, n)| (vec![0.0; *n], vec![0.0; *n])).collect::<Vec<(Vec<f64>, Vec<f64>)>>();
    let c = m.c0;
    let four_pi = 4.0 * std::f64::consts::PI;
    let sums = (0..np)
        .into_par_iter()
        .try_fold(
            || (zero(), History::default(), vec![], vec![], vec![]),
            |(mut acc, mut h, mut q, mut l, mut buf), j| {
                surface.history(j, m, &mut h);
                // Q = ρ₀ U_n and L_i in the still fluid's frame, and their time derivatives
                q.clear();
                l.clear();
                for k in 0..kn {
                    let n = h.n[k];
                    let vm = sub(h.v[k], m.flow);
                    let um = sub(h.u[k], m.flow);
                    let rel = dot(sub(h.u[k], h.v[k]), n);
                    q.push([m.rho0 * dot(vm, n) + h.rho[k] * rel]);
                    l.push(add(scale(n, h.p[k]), scale(um, h.rho[k] * rel)));
                }
                let (mut qd, mut ld) = (vec![], vec![]);
                derivative(&q, dtau, &mut qd);
                derivative(&l, dtau, &mut ld);
                let w = h.area / four_pi;
                for (r, x) in receivers.iter().enumerate() {
                    // each sample's contribution at its own reception time
                    buf.clear();
                    for k in 1..kn - 1 {
                        let y = h.y[k];
                        let delay = m.delay(*x, y);
                        let rv = sub(sub(*x, y), scale(m.flow, delay));
                        let rr = c * delay;
                        if rr <= 0.0 {
                            return Err(format!("receiver {} lies on the surface", r + 1));
                        }
                        let rh = scale(rv, 1.0 / rr);
                        let mach = scale(sub(h.v[k], m.flow), 1.0 / c);
                        let mr = dot(mach, rh);
                        let m2 = dot(mach, mach);
                        let one = 1.0 - mr;
                        if one <= 0.0 {
                            return Err("a panel moves towards a receiver at or above the speed of sound".into());
                        }
                        let mdot_r = dot(h.a[k], rh) / c;
                        let conv = rr * mdot_r + c * (mr - m2);
                        let thick = qd[k][0] / (rr * one * one) + q[k][0] * conv / (rr * rr * one * one * one);
                        let lr = dot(l[k], rh);
                        let load = dot(ld[k], rh) / (c * rr * one * one) + (lr - dot(l[k], mach)) / (rr * rr * one * one) + lr * conv / (c * rr * rr * one * one * one);
                        buf.push((times[k] + delay, thick * w, load * w));
                    }
                    // to the receiver's grid: cubic through the four samples round each time
                    let (t0, nt) = grids[r];
                    let (at, al) = &mut acc[r];
                    let ts: Vec<f64> = buf.iter().map(|b| b.0).collect();
                    let th: Vec<f64> = buf.iter().map(|b| b.1).collect();
                    let lo: Vec<f64> = buf.iter().map(|b| b.2).collect();
                    let mut s = 1; // ts[s] <= t < ts[s + 1], s from 1 so s − 1 exists
                    for i in 0..nt {
                        let t = t0 + i as f64 * dtau;
                        while s + 2 < ts.len() - 1 && ts[s + 1] <= t {
                            s += 1;
                        }
                        let a = s - 1;
                        at[i] += lagrange4(&ts[a..a + 4], &th[a..a + 4], t);
                        al[i] += lagrange4(&ts[a..a + 4], &lo[a..a + 4], t);
                    }
                }
                Ok((acc, h, q, l, buf))
            },
        )
        .map(|r| r.map(|(acc, ..)| acc))
        .try_reduce(zero, |mut a, b| {
            for ((at, al), (bt, bl)) in a.iter_mut().zip(b) {
                for (x, y) in at.iter_mut().zip(bt) {
                    *x += y;
                }
                for (x, y) in al.iter_mut().zip(bl) {
                    *x += y;
                }
            }
            Ok(a)
        })?;
    Ok(sums
        .into_iter()
        .zip(grids)
        .map(|((thickness, loading), (t0, _))| Signal { t0, dt: dtau, p: thickness.iter().zip(&loading).map(|(a, b)| a + b).collect(), thickness, loading })
        .collect())
}

/// Curle's compact dipole (Curle 1955, "The influence of solid boundaries upon aerodynamic
/// sound", Proc. R. Soc. Lond. A 231, 505–514): the sound of the force `f_k` the body exerts on
/// the fluid (minus the force on the body) at the times `times`, radiated from one point
/// `centre` at rest in the frame of the data. In still fluid
/// `4π p' = [ r̂·Ḟ / (c r) + r̂·F / r² ]_ret`; with a far field moving past, the loading terms of
/// formulation 1A for a point source moving at −U.
pub fn curle(times: &[f64], force: &[V3], centre: V3, m: &Medium, receivers: &[V3]) -> Result<Vec<Signal>, String> {
    if times.len() != force.len() {
        return Err("one force a time".into());
    }
    let point = Surface {
        times: times.to_vec(),
        area: vec![1.0],
        centre: vec![centre],
        normal: vec![[1.0, 0.0, 0.0]],
        motion: Motion::Fixed,
        flow: Flow::Walls { p: vec![0.0; times.len()] },
        p_shift: 0.0,
        u_shift: [0.0; 3],
    };
    Compact { point, force }.solve(m, receivers)
}

/// A point carrying a force: [`Panels`] with the loading vector set straight from the force.
struct Compact<'a> {
    point: Surface,
    force: &'a [V3],
}

impl Compact<'_> {
    fn solve(&self, m: &Medium, receivers: &[V3]) -> Result<Vec<Signal>, String> {
        solve(self, m, receivers).map(|v| {
            v.into_iter()
                .map(|mut s| {
                    // no thickness noise from a point at rest
                    s.p = s.loading.clone();
                    s.thickness.iter_mut().for_each(|x| *x = 0.0);
                    s
                })
                .collect()
        })
    }
}

impl Panels for Compact<'_> {
    fn count(&self) -> usize {
        1
    }
    fn times(&self) -> &[f64] {
        &self.point.times
    }
    fn position(&self, _: usize, _: usize) -> V3 {
        self.point.centre[0]
    }
    /// The loading vector L = p n of a unit-area panel is the force when p = |F| along n = F/|F|;
    /// written as three panels' worth in one by giving p and n per sample.
    fn history(&self, j: usize, m: &Medium, h: &mut History) {
        self.point.history(j, m, h);
        for (k, f) in self.force.iter().enumerate() {
            let mag = dot(*f, *f).sqrt();
            h.p[k] = mag;
            h.n[k] = if mag > 0.0 { scale(*f, 1.0 / mag) } else { [1.0, 0.0, 0.0] };
            // the point does not move: no thickness term, so U_n plays no part
            h.u[k] = h.v[k];
        }
    }
}

/// The force the panels exert on the fluid at each sample, `Σ p' n dS` (n into the fluid), and
/// their area-weighted centre at time 0: what Curle's compact dipole takes from wall panels.
pub fn wall_force(s: &Surface) -> (Vec<V3>, V3) {
    let n = s.count();
    let total: f64 = s.area.iter().sum();
    let centre = if total > 0.0 { (0..n).fold([0.0; 3], |c, j| add(c, scale(s.centre[j], s.area[j] / total))) } else { [0.0; 3] };
    let p = match &s.flow {
        Flow::Walls { p } | Flow::Permeable { p, .. } => p,
    };
    let force = (0..s.times.len())
        .map(|k| {
            let mut f = [0.0; 3];
            for j in 0..n {
                let normal = match &s.motion {
                    Motion::Sampled { normal, .. } => normal[k * n + j].map(f64::from),
                    _ => s.normal[j],
                };
                f = add(f, scale(normal, (p[k * n + j] as f64 + s.p_shift) * s.area[j]));
            }
            f
        })
        .collect();
    (force, centre)
}
