// SPDX-License-Identifier: AGPL-3.0-or-later
//! The dynamic mooring line: a lumped-mass model ("dynamic (lumped mass) mooring" of STAR-CCM+
//! DFBI couplings, lumped-mass or finite-element line dynamics in offshore practice).
//!
//! The line of unstretched length L is cut into N segments of length l = L/N with point masses at
//! the N + 1 nodes (Hall & Goupee 2015, *Validation of a lumped-mass mooring line model with
//! DeepCwind semisubmersible model test data*, Ocean Engineering 104, 590–603; the same model
//! family as Huang 1994, *Dynamic analysis of three-dimensional marine cables*, Ocean Engineering
//! 21, 587–605, with the segments' mass lumped). Node 0 is the anchor, fixed on the seabed
//! (or in the water), node N is the fairlead and follows the body. For the free nodes i:
//!
//!   (m_i I + A_i) r̈_i = T_i e_i − T_{i−1} e_{i−1} + W_i + D_i + B_i + C_i
//!
//! * m_i = μ (l_{i−1} + l_i)/2 (the end nodes carry half a segment), μ the line's mass per
//!   length, plus a clump weight or buoy sitting at the node;
//! * the segments are tension-only axial springs and dampers: T = EA ε + BA ε̇ for the strain
//!   ε = |Δr|/l − 1 > 0, and 0 for a slack segment (ε ≤ 0); the damping BA (N·s) comes from a
//!   damping ratio ζ of the segment's critical damping, BA = ζ l √(2 EA μ_a) (two masses
//!   l μ_a joined by the spring EA/l and the damper BA/l: critical damping c = √(2 k m));
//! * W_i is the weight in water of the line's half segments (weight less buoyancy, w per
//!   length) and of the clump (m g − ρ V g);
//! * D_i is Morison's drag of the half segments on the velocity relative to the water u, with
//!   the node's tangent q = (r_{i+1} − r_{i−1})/|…| and the hydrodynamic diameter d:
//!   ½ ρ d l_i [C_dn |u_n| u_n + C_dt |u_t| u_t] (Faltinsen 1990, *Sea Loads on Ships and Offshore
//!   Structures*, sec. 3.4; Hall & Goupee 2015);
//! * A_i is the added mass ρ (π d²/4) l_i [C_an (I − q qᵀ) + C_at q qᵀ] (Hall & Goupee 2015);
//!   a clump adds half the displaced water's mass (a sphere's C_a = 0.5);
//! * B_i is the seabed: a vertical spring and damper below the seabed (K d l_i δ − c v_z, never
//!   pulling, c a damping ratio of the node's critical damping) and Coulomb friction μ_s F_n
//!   smoothed by a linear law below a small slip speed v_s: −μ_s F_n v_h / max(|v_h|, v_s).
//!
//! No bending stiffness and no torsion; the water's own acceleration loads (Froude–Krylov and
//! the inertia part of Morison's equation) are left out: the water moves the line by drag.
//!
//! Time stepping: the classical fourth-order Runge–Kutta scheme with substeps below the
//! stability limit set by the axial wave speed c = √(EA/μ): the highest frequency of the chain
//! is about 2c/l, and RK4 is stable for ω h < 2.8; the substep is 1.2/(ω_max (1 + 2ζ)). The
//! fairlead moves over a coupling step on the cubic Hermite path through its start and trial
//! positions and velocities, so the force returned to the body follows the coupling iterations.
//!
//! Start: the nodes lie on the quasi-static elastic catenary of the same line (Irvine 1981,
//! *Cable Structures*), with its stretch; [`DynamicLine::settle`] then relaxes them to the
//! lumped model's own equilibrium by kinetic damping (Cundall 1976's dynamic relaxation: all
//! velocities are zeroed at every kinetic energy peak), so a run starts without a snap.

use super::catenary::{self, CatenaryLine, Shape};
use crate::math::{v3, Vec3};
use std::sync::Arc;

/// The water's velocity at a point and time (world frame): waves and a current. Cloning is
/// cheap (shared).
#[derive(Clone)]
pub struct Water(pub Arc<dyn Fn(Vec3, f64) -> Vec3 + Send + Sync>);

impl std::fmt::Debug for Water {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Water(..)")
    }
}

impl PartialEq for Water {
    fn eq(&self, o: &Water) -> bool {
        Arc::ptr_eq(&self.0, &o.0)
    }
}

/// A clump weight or a buoy at a distance along the line from the anchor, SI units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Clump {
    /// Distance along the line from the anchor (unstretched), m; the nearest node carries it.
    pub at: f64,
    /// Mass, kg.
    pub mass: f64,
    /// Displaced volume, m³ (a buoy: large; a clump weight: small).
    pub volume: f64,
}

/// What a step needs to know about the world.
#[derive(Clone, Copy)]
pub struct Env<'a> {
    /// Unit vector against gravity.
    pub up: Vec3,
    /// The anchor, world coordinates, m: node 0, and the seabed's height along `up`.
    pub anchor: Vec3,
    pub water: Option<&'a Water>,
}

/// The fairlead's motion over one coupling step: a cubic Hermite path.
#[derive(Clone, Copy, Debug)]
pub struct Path {
    pub p0: Vec3,
    pub v0: Vec3,
    pub p1: Vec3,
    pub v1: Vec3,
    pub dt: f64,
}

impl Path {
    pub fn fixed(p: Vec3) -> Path {
        Path { p0: p, v0: Vec3::ZERO, p1: p, v1: Vec3::ZERO, dt: 0.0 }
    }

    /// Position and velocity a time `tau` into the step.
    pub fn at(&self, tau: f64) -> (Vec3, Vec3) {
        if !(self.dt > 0.0) {
            return (self.p1, self.v1);
        }
        let s = (tau / self.dt).clamp(0.0, 1.0);
        let (s2, s3) = (s * s, s * s * s);
        let (h00, h10, h01, h11) = (2.0 * s3 - 3.0 * s2 + 1.0, s3 - 2.0 * s2 + s, -2.0 * s3 + 3.0 * s2, s3 - s2);
        let (d00, d10, d01, d11) = (6.0 * s2 - 6.0 * s, 3.0 * s2 - 4.0 * s + 1.0, -6.0 * s2 + 6.0 * s, 3.0 * s2 - 2.0 * s);
        let p = self.p0 * h00 + self.v0 * (h10 * self.dt) + self.p1 * h01 + self.v1 * (h11 * self.dt);
        let v = (self.p0 * d00 + self.v0 * (d10 * self.dt) + self.p1 * d01 + self.v1 * (d11 * self.dt)) / self.dt;
        (p, v)
    }
}

/// A line cut into segments with point masses, and its state. SI units.
#[derive(Clone, Debug, PartialEq)]
pub struct DynamicLine {
    /// Unstretched length, m.
    pub length: f64,
    /// Segments (nodes − 1), at least 2.
    pub segments: usize,
    /// Mass per length in air, kg/m.
    pub mass_per_length: f64,
    /// Weight per length in water (weight less buoyancy), N/m (may be 0).
    pub weight: f64,
    /// Axial stiffness EA, N.
    pub ea: f64,
    /// Internal damping BA, N·s (the segment's force is EA ε + BA ε̇).
    pub ba: f64,
    /// Hydrodynamic diameter, m.
    pub diameter: f64,
    /// Drag coefficients (normal, tangential) and added-mass coefficients (normal, tangential),
    /// on the hydrodynamic diameter.
    pub cdn: f64,
    pub cdt: f64,
    pub can: f64,
    pub cat: f64,
    /// Seabed stiffness, N/m per m² of line's projected area and per m of depth (Pa/m).
    pub seabed_stiffness: f64,
    /// Seabed damping, as a ratio of the node's critical damping.
    pub seabed_damping: f64,
    /// Coulomb friction coefficient on the seabed.
    pub seabed_friction: f64,
    /// Slip speed below which the friction grows linearly, m/s.
    pub slip_speed: f64,
    /// Uniform current, m/s (world frame), added to the waves.
    pub current: Vec3,
    /// Water density, kg/m³, and gravity, m/s².
    pub water_density: f64,
    pub g: f64,
    pub clumps: Vec<Clump>,
    /// Relax the start to the lumped model's equilibrium before the run.
    pub settle: bool,
    /// The last catenary solution (H, V), the next one's start.
    pub last: Option<(f64, f64)>,
    /// Node positions and velocities (N + 1 each); empty until the line is started.
    x: Vec<Vec3>,
    v: Vec<Vec3>,
    /// The committed state at the start of the coupling step.
    x0: Vec<Vec3>,
    v0: Vec<Vec3>,
    /// Segment tensions at the end of the last advance, N.
    ten: Vec<f64>,
    /// Force of the line on the fairlead at the end of the last advance, N (world).
    force: Vec3,
    /// Fairlead tension (|force|) of the committed state, and the largest rate of rise seen.
    t_committed: f64,
    pub max_rise_rate: f64,
    /// Rise rate of the last coupling step, N/s.
    pub rise_rate: f64,
    /// Substeps and the largest a step took, for the run's notes.
    pub substeps: usize,
    /// Set when the line state became non-finite.
    pub failed: bool,
}

impl DynamicLine {
    /// A line with the given mass, weight and stiffness and hydrodynamic coefficients from
    /// Hall & Goupee (2015)-like values; the rest is set by the caller.
    pub fn new(length: f64, segments: usize, mass_per_length: f64, weight: f64, ea: f64) -> DynamicLine {
        DynamicLine {
            length,
            segments: segments.max(2),
            mass_per_length,
            weight,
            ea,
            ba: 0.0,
            diameter: 0.0,
            cdn: 0.0,
            cdt: 0.0,
            can: 0.0,
            cat: 0.0,
            seabed_stiffness: 3.0e6,
            seabed_damping: 1.0,
            seabed_friction: 0.0,
            slip_speed: 0.01,
            current: Vec3::ZERO,
            water_density: 1025.0,
            g: 9.80665,
            clumps: vec![],
            settle: true,
            last: None,
            x: vec![],
            v: vec![],
            x0: vec![],
            v0: vec![],
            ten: vec![],
            force: Vec3::ZERO,
            t_committed: 0.0,
            max_rise_rate: 0.0,
            rise_rate: 0.0,
            substeps: 0,
            failed: false,
        }
    }

    /// BA from a damping ratio ζ of the segment's critical damping: ζ l √(2 EA μ_a), with the
    /// axial added mass in μ_a.
    pub fn ba_from_ratio(&self, zeta: f64) -> f64 {
        let area = std::f64::consts::PI * self.diameter * self.diameter / 4.0;
        let mu = self.mass_per_length + self.water_density * area * self.cat;
        zeta * self.l0() * (2.0 * self.ea * mu).sqrt()
    }

    pub fn l0(&self) -> f64 {
        self.length / self.segments as f64
    }

    /// Whether the line has been started (nodes placed).
    pub fn started(&self) -> bool {
        !self.x.is_empty()
    }

    /// The catenary of the same line, for the statics and the start.
    pub fn catenary(&self) -> Option<CatenaryLine> {
        (self.weight > 1e-9).then_some(CatenaryLine { length: self.length, weight: self.weight, ea: self.ea, seabed_friction: self.seabed_friction.max(0.0), seabed: true })
    }

    /// The node positions, anchor first, world coordinates (empty before the start).
    pub fn nodes(&self) -> &[Vec3] {
        &self.x
    }

    pub fn velocities(&self) -> &[Vec3] {
        &self.v
    }

    /// Tensions of the segments at the last advance, N.
    pub fn segment_tensions(&self) -> &[f64] {
        &self.ten
    }

    /// The line's force on the fairlead at the last advance, N (world).
    pub fn fairlead_force(&self) -> Vec3 {
        self.force
    }

    fn node_len(&self, i: usize) -> f64 {
        if i == 0 || i == self.segments {
            0.5 * self.l0()
        } else {
            self.l0()
        }
    }

    fn clump_at(&self, i: usize) -> (f64, f64) {
        let n = self.segments;
        let l0 = self.l0();
        let (mut m, mut vol) = (0.0, 0.0);
        for c in &self.clumps {
            let k = ((c.at / l0).round().max(1.0) as usize).min(n - 1);
            if k == i {
                m += c.mass;
                vol += c.volume;
            }
        }
        (m, vol)
    }

    /// Mass (kg) and added-mass coefficients of node i: (a, b) with M = a I + b q qᵀ.
    fn mass(&self, i: usize, q: Vec3) -> (f64, f64, Vec3) {
        let li = self.node_len(i);
        let area = std::f64::consts::PI * self.diameter * self.diameter / 4.0;
        let (cm, cv) = self.clump_at(i);
        let ma = self.water_density * area * li;
        let a = self.mass_per_length * li + cm + 0.5 * self.water_density * cv + ma * self.can;
        let b = ma * (self.cat - self.can);
        (a, b, q)
    }

    fn tangent(x: &[Vec3], i: usize, n: usize) -> Vec3 {
        let (a, b) = if i == 0 {
            (0, 1)
        } else if i == n {
            (n - 1, n)
        } else {
            (i - 1, i + 1)
        };
        let d = x[b] - x[a];
        let m = d.norm();
        if m > 1e-12 {
            d / m
        } else {
            Vec3::Z
        }
    }

    /// The forces on every node (not the inertia), and the segment tensions.
    fn forces(&self, env: &Env, t: f64, x: &[Vec3], v: &[Vec3], f: &mut [Vec3], ten: &mut [f64]) {
        let n = self.segments;
        let l0 = self.l0();
        for fi in f.iter_mut() {
            *fi = Vec3::ZERO;
        }
        for i in 0..n {
            let d = x[i + 1] - x[i];
            let len = d.norm();
            if len < 1e-12 {
                ten[i] = 0.0;
                continue;
            }
            let e = d / len;
            let eps = len / l0 - 1.0;
            let tt = if eps > 0.0 { (self.ea * eps + self.ba * (v[i + 1] - v[i]).dot(e) / l0).max(0.0) } else { 0.0 };
            ten[i] = tt;
            f[i] += e * tt;
            f[i + 1] -= e * tt;
        }
        let area_d = self.diameter;
        let rho = self.water_density;
        let zb = env.anchor.dot(env.up);
        for i in 0..=n {
            let li = self.node_len(i);
            let (cm, cv) = self.clump_at(i);
            // weight in water of the line and the clump
            f[i] -= env.up * (self.weight * li + (cm - rho * cv) * self.g);
            if i == 0 {
                continue;
            }
            // Morison drag on the velocity relative to the water
            if self.diameter > 0.0 && (self.cdn > 0.0 || self.cdt > 0.0) {
                let q = Self::tangent(x, i, n);
                let uw = self.current + env.water.map_or(Vec3::ZERO, |w| (w.0)(x[i], t));
                let u = uw - v[i];
                let ut = q * u.dot(q);
                let un = u - ut;
                f[i] += un * (0.5 * rho * area_d * li * self.cdn * un.norm()) + ut * (0.5 * rho * area_d * li * self.cdt * ut.norm());
            }
            // the seabed (the line's free nodes and the fairlead's half segment alike)
            if i < n && self.seabed_stiffness > 0.0 {
                let delta = zb - x[i].dot(env.up);
                if delta > 0.0 {
                    let (a, _, _) = self.mass(i, Vec3::Z);
                    let k = self.seabed_stiffness * self.diameter.max(1e-3) * li;
                    let c = 2.0 * self.seabed_damping * (k * a).sqrt();
                    let vz = v[i].dot(env.up);
                    let fnorm = (k * delta - c * vz).max(0.0);
                    f[i] += env.up * fnorm;
                    if self.seabed_friction > 0.0 && fnorm > 0.0 {
                        let vh = v[i] - env.up * vz;
                        let s = vh.norm().max(self.slip_speed.max(1e-9));
                        f[i] -= vh * (self.seabed_friction * fnorm / s);
                    }
                }
            }
        }
    }

    /// Accelerations of the free nodes 1..N−1 into `a` (zero at the ends).
    fn accelerations(&self, env: &Env, t: f64, x: &[Vec3], v: &[Vec3], a: &mut [Vec3], f: &mut [Vec3], ten: &mut [f64]) {
        let n = self.segments;
        self.forces(env, t, x, v, f, ten);
        a[0] = Vec3::ZERO;
        a[n] = Vec3::ZERO;
        for i in 1..n {
            let q = Self::tangent(x, i, n);
            let (m, b, _) = self.mass(i, q);
            // (m I + b q qᵀ)⁻¹ F = F/m − b (q·F) q / (m (m + b))
            a[i] = f[i] / m - q * (b * q.dot(f[i]) / (m * (m + b)));
        }
    }

    /// The largest stable substep, s.
    pub fn stable_dt(&self) -> f64 {
        let l0 = self.l0();
        let k = self.ea / l0;
        let mut w2: f64 = 0.0;
        for i in 1..self.segments {
            let li = self.node_len(i);
            let (cm, cv) = self.clump_at(i);
            let m = (self.mass_per_length * li + cm + 0.5 * self.water_density * cv).max(1e-12);
            let mut kk = 2.0 * k;
            if self.seabed_stiffness > 0.0 {
                kk += self.seabed_stiffness * self.diameter.max(1e-3) * li * (1.0 + 2.0 * self.seabed_damping);
            }
            w2 = w2.max(kk / m);
        }
        let zeta = self.ba / (l0 * (2.0 * self.ea * self.mass_per_length).sqrt()).max(1e-300);
        1.2 / (w2.sqrt().max(1e-12) * (1.0 + 2.0 * zeta.min(5.0)))
    }

    /// Place the nodes on the catenary of the line (with its stretch) from the anchor to the
    /// fairlead `f`, at rest; settle them when asked. Err says why the catenary was not used
    /// (the nodes then lie on the straight line).
    pub fn start(&mut self, env: &Env, f: Vec3) -> Option<String> {
        let n = self.segments;
        let d = f - env.anchor;
        let z = d.dot(env.up);
        let hv = d - env.up * z;
        let xh = hv.norm();
        let eh = if xh > 1e-12 { hv / xh } else { Vec3::ZERO };
        let mut note = None;
        let pts: Vec<(f64, f64)> = match self.catenary().map(|c| (c, catenary::solve(&c, xh, z, self.last))) {
            Some((c, Ok(sol))) => {
                self.last = (sol.h > 0.0).then_some((sol.h, sol.v));
                if sol.shape == Shape::Taut && sol.h == 0.0 && sol.v == 0.0 {
                    (0..=n).map(|i| (xh * i as f64 / n as f64, z * i as f64 / n as f64)).collect()
                } else {
                    catenary::profile(&c, &sol, xh, z, n)
                }
            }
            Some((_, Err(e))) => {
                note = Some(format!("the dynamic line starts straight: {e}"));
                (0..=n).map(|i| (xh * i as f64 / n as f64, z * i as f64 / n as f64)).collect()
            }
            None => (0..=n).map(|i| (xh * i as f64 / n as f64, z * i as f64 / n as f64)).collect(),
        };
        self.x = pts.iter().map(|(px, pz)| env.anchor + eh * *px + env.up * *pz).collect();
        self.x[0] = env.anchor;
        self.x[n] = f;
        self.v = vec![Vec3::ZERO; n + 1];
        self.ten = vec![0.0; n];
        if self.settle {
            self.relax(env, f, 300);
        }
        self.refresh(env, 0.0);
        self.accept();
        note
    }

    /// The nodes' forces and the fairlead's at the current state (time t).
    pub fn refresh(&mut self, env: &Env, t: f64) {
        let n = self.segments;
        let mut f = vec![Vec3::ZERO; n + 1];
        let mut ten = vec![0.0; n];
        self.forces(env, t, &self.x, &self.v, &mut f, &mut ten);
        self.force = f[n];
        self.ten = ten;
    }

    /// The static equilibrium of the nodes with the fairlead held at `f` (zero velocities, the
    /// water's current and the seabed in the forces): Newton iterations on the nodes' force
    /// balance with the tangent stiffness by finite differences and Levenberg–Marquardt damping
    /// (a damped step is taken whenever the full one does not lower the residual), which
    /// handles slack segments and the one-sided seabed. Returns the iterations taken.
    fn newton(&mut self, env: &Env, f: Vec3, max_iter: usize) -> (usize, bool) {
        let n = self.segments;
        self.x[n] = f;
        self.v = vec![Vec3::ZERO; n + 1];
        let m = 3 * (n - 1);
        let zero = vec![Vec3::ZERO; n + 1];
        let mut ten = vec![0.0; n];
        let mut fo = vec![Vec3::ZERO; n + 1];
        let tscale = (self.weight * self.length).max(self.ea * 1e-6).max(1e-6);
        let mut resid = |this: &DynamicLine, x: &[Vec3], out: &mut Vec<f64>| -> f64 {
            this.forces(env, 0.0, x, &zero, &mut fo, &mut ten);
            out.clear();
            for p in fo.iter().take(n).skip(1) {
                out.extend([p.x, p.y, p.z]);
            }
            out.iter().map(|c| c * c).sum::<f64>().sqrt()
        };
        let mut f0 = vec![];
        let mut r0 = resid(self, &self.x, &mut f0);
        let mut mu = 1e-9;
        let h = 1e-6 * self.l0().max(1e-3);
        for it in 0..max_iter {
            if f0.iter().fold(0.0f64, |a, c| a.max(c.abs())) <= 1e-9 * tscale {
                return (it, true);
            }
            // tangent stiffness K = −∂F/∂x by forward differences
            let mut kmat = vec![0.0; m * m];
            let mut fp = vec![];
            let mut xp = self.x.clone();
            for j in 0..m {
                let (node, c) = (1 + j / 3, j % 3);
                let old = xp[node][c];
                xp[node][c] = old + h;
                resid(self, &xp, &mut fp);
                xp[node][c] = old;
                for i in 0..m {
                    kmat[i * m + j] = -(fp[i] - f0[i]) / h;
                }
            }
            for i in 0..m {
                for j in 0..i {
                    let a = 0.5 * (kmat[i * m + j] + kmat[j * m + i]);
                    kmat[i * m + j] = a;
                    kmat[j * m + i] = a;
                }
            }
            let dmax = (0..m).map(|i| kmat[i * m + i]).fold(1e-3 * self.ea / self.l0(), f64::max);
            let mut accepted = false;
            let mut a = kmat.clone();
            for i in 0..m {
                a[i * m + i] += mu * dmax;
            }
            if let Some(d) = solve_dense(&mut a, f0.clone()) {
                // never move a node by more than a segment in one step, then back off until the
                // residual falls (a slack segment has no stiffness until it is taut)
                let big = (0..m / 3).map(|k| v3(d[3 * k], d[3 * k + 1], d[3 * k + 2]).norm()).fold(0.0, f64::max);
                let mut scale = if big > self.l0() { self.l0() / big } else { 1.0 };
                for _ in 0..60 {
                    let mut xn = self.x.clone();
                    for k in 0..m / 3 {
                        xn[1 + k] += v3(d[3 * k], d[3 * k + 1], d[3 * k + 2]) * scale;
                    }
                    let mut fnew = vec![];
                    let rn = resid(self, &xn, &mut fnew);
                    if rn.is_finite() && rn < r0 {
                        self.x = xn;
                        f0 = fnew;
                        r0 = rn;
                        accepted = true;
                        break;
                    }
                    scale *= 0.5;
                }
                mu = if scale >= 0.99 { (mu * 0.3).max(1e-14) } else { (mu * 3.0).min(1e3) };
            } else {
                mu = (mu * 10.0).min(1e3);
                accepted = mu < 1e3;
            }
            if !accepted {
                return (it, false);
            }
        }
        (max_iter, false)
    }

    /// The static equilibrium with the fairlead held at `f`: Newton iterations when the nodes
    /// start near it, with rounds of dynamic relaxation (fictitious masses ½ h² Σ|K_ij| after
    /// Barnes 1977, velocities zeroed at kinetic energy peaks, Cundall 1976) to bring slack or
    /// far-off nodes to where Newton's method converges. Returns the iterations taken.
    pub fn relax(&mut self, env: &Env, f: Vec3, max_iter: usize) -> usize {
        let mut total = 0;
        for _ in 0..8 {
            let (it, ok) = self.newton(env, f, max_iter);
            total += it;
            if ok {
                break;
            }
            total += self.relax_dynamic(env, f, 20_000);
        }
        total
    }

    fn relax_dynamic(&mut self, env: &Env, f: Vec3, max_steps: usize) -> usize {
        let n = self.segments;
        self.x[n] = f;
        self.v = vec![Vec3::ZERO; n + 1];
        let k = self.ea / self.l0();
        let mfict: Vec<f64> = (0..=n)
            .map(|i| {
                // the row sum of |K|: 4 EA/l (a node and its two neighbours) and the seabed's
                let mut kk = 4.0 * k;
                if self.seabed_stiffness > 0.0 {
                    kk += self.seabed_stiffness * self.diameter.max(1e-3) * self.node_len(i);
                }
                0.55 * kk
            })
            .collect();
        let (mut fo, mut ten) = (vec![Vec3::ZERO; n + 1], vec![0.0; n]);
        let mut ke_prev = 0.0;
        for step in 1..=max_steps {
            let vel = self.v.clone();
            self.forces(env, 0.0, &self.x, &vel, &mut fo, &mut ten);
            let mut ke = 0.0;
            for i in 1..n {
                self.v[i] += fo[i] / mfict[i];
                self.x[i] += self.v[i];
                ke += 0.5 * mfict[i] * self.v[i].norm2();
            }
            if ke < ke_prev {
                for i in 1..n {
                    self.v[i] = Vec3::ZERO;
                }
                ke_prev = 0.0;
            } else {
                ke_prev = ke;
            }
            let _ = step;
        }
        self.v = vec![Vec3::ZERO; n + 1];
        max_steps
    }

    /// Advance the line from the state at the start of the step over `path.dt` with the
    /// fairlead moving on `path`, time `t0` at the start (RK4 with substeps). The state at the
    /// start is the committed one ([`accept`]), so repeated calls with different paths are the
    /// coupling iterations of one step.
    pub fn advance(&mut self, env: &Env, t0: f64, path: &Path) {
        let n = self.segments;
        self.x.clone_from(&self.x0);
        self.v.clone_from(&self.v0);
        let dt = path.dt;
        let nsub = if dt > 0.0 { (dt / self.stable_dt()).ceil().max(1.0) as usize } else { 0 };
        self.substeps = nsub;
        let h = if nsub > 0 { dt / nsub as f64 } else { 0.0 };
        let m = n + 1;
        let (mut fo, mut ten) = (vec![Vec3::ZERO; m], vec![0.0; n]);
        let mut k = [
            (vec![Vec3::ZERO; m], vec![Vec3::ZERO; m]),
            (vec![Vec3::ZERO; m], vec![Vec3::ZERO; m]),
            (vec![Vec3::ZERO; m], vec![Vec3::ZERO; m]),
            (vec![Vec3::ZERO; m], vec![Vec3::ZERO; m]),
        ];
        let (mut xs, mut vs) = (self.x.clone(), self.v.clone());
        for s in 0..nsub {
            let tau = s as f64 * h;
            let x_start = self.x.clone();
            let v_start = self.v.clone();
            for stage in 0..4 {
                let (c, w) = match stage {
                    0 => (0.0, 0.0),
                    1 => (0.5, 0.5),
                    2 => (0.5, 0.5),
                    _ => (1.0, 1.0),
                };
                // stage state
                xs.clone_from(&x_start);
                vs.clone_from(&v_start);
                if stage > 0 {
                    let (pk_x, pk_v) = (&k[stage - 1].0, &k[stage - 1].1);
                    for i in 1..n {
                        xs[i] = x_start[i] + pk_x[i] * (w * h);
                        vs[i] = v_start[i] + pk_v[i] * (w * h);
                    }
                }
                let (pf, vf) = path.at(tau + c * h);
                xs[n] = pf;
                vs[n] = vf;
                let mut acc = vec![Vec3::ZERO; m];
                self.accelerations(env, t0 + tau + c * h, &xs, &vs, &mut acc, &mut fo, &mut ten);
                k[stage].0[1..n].copy_from_slice(&vs[1..n]);
                k[stage].1[1..n].copy_from_slice(&acc[1..n]);
            }
            for i in 1..n {
                self.x[i] = x_start[i] + (k[0].0[i] + k[1].0[i] * 2.0 + k[2].0[i] * 2.0 + k[3].0[i]) * (h / 6.0);
                self.v[i] = v_start[i] + (k[0].1[i] + k[1].1[i] * 2.0 + k[2].1[i] * 2.0 + k[3].1[i]) * (h / 6.0);
            }
            let (pf, vf) = path.at(tau + h);
            self.x[n] = pf;
            self.v[n] = vf;
        }
        if nsub == 0 {
            self.x[n] = path.p1;
            self.v[n] = path.v1;
        }
        self.refresh(env, t0 + dt);
        self.failed = self.x.iter().any(|p| !p.is_finite()) || !self.force.is_finite();
        self.rise_rate = if dt > 0.0 { (self.force.norm() - self.t_committed) / dt } else { 0.0 };
    }

    /// Keep the current state as the one the next step starts from.
    pub fn accept(&mut self) {
        self.x0.clone_from(&self.x);
        self.v0.clone_from(&self.v);
        self.t_committed = self.force.norm();
        if self.rise_rate.is_finite() && self.rise_rate > self.max_rise_rate {
            self.max_rise_rate = self.rise_rate;
        }
    }

    /// Back to the committed state (a rejected step).
    pub fn rollback(&mut self) {
        self.x.clone_from(&self.x0);
        self.v.clone_from(&self.v0);
    }

    /// Kinetic, elastic and gravitational energy, J (the gravitational one relative to the
    /// anchor's height).
    pub fn energy(&self, env: &Env) -> f64 {
        let n = self.segments;
        let mut e = 0.0;
        for i in 1..n {
            let q = Self::tangent(&self.x, i, n);
            let (m, b, _) = self.mass(i, q);
            e += 0.5 * (m * self.v[i].norm2() + b * self.v[i].dot(q).powi(2));
        }
        for i in 0..n {
            let eps = (self.x[i + 1] - self.x[i]).norm() / self.l0() - 1.0;
            if eps > 0.0 {
                e += 0.5 * self.ea * eps * eps * self.l0();
            }
        }
        for i in 0..=n {
            let (cm, cv) = self.clump_at(i);
            e += (self.weight * self.node_len(i) + (cm - self.water_density * cv) * self.g) * (self.x[i] - env.anchor).dot(env.up);
        }
        e
    }

    /// Set the committed state: node positions and velocities (N + 1 each).
    pub fn set_state(&mut self, env: &Env, x: Vec<Vec3>, v: Vec<Vec3>) {
        assert_eq!(x.len(), self.segments + 1);
        assert_eq!(v.len(), x.len());
        self.x = x;
        self.v = v;
        self.ten = vec![0.0; self.segments];
        self.refresh(env, 0.0);
        self.accept();
    }

    /// Tension at the anchor, N.
    pub fn anchor_tension(&self) -> f64 {
        self.ten.first().copied().unwrap_or(0.0)
    }

    /// Length resting on the seabed, m (nodes in contact, a segment each).
    pub fn laid(&self, env: &Env) -> f64 {
        let zb = env.anchor.dot(env.up);
        self.x.iter().skip(1).take(self.segments.saturating_sub(1)).filter(|p| p.dot(env.up) <= zb + 1e-9).count() as f64 * self.l0()
    }

    /// The state for a restart file: positions and velocities of the committed state.
    pub fn save(&self, w: &mut crate::contract::Writer) {
        w.u64("started", u64::from(self.started()));
        let flat = |a: &[Vec3]| a.iter().flat_map(|p| [p.x, p.y, p.z]).collect::<Vec<f64>>();
        w.f64s("x", &flat(&self.x0));
        w.f64s("v", &flat(&self.v0));
        w.f64("t_committed", self.t_committed);
        w.f64("max_rise_rate", self.max_rise_rate);
        w.f64s("last", &self.last.map_or(vec![], |(h, v)| vec![h, v]));
    }

    pub fn load(&mut self, r: &crate::contract::Reader) -> Result<(), crate::contract::CheckpointError> {
        let unflat = |a: Vec<f64>| a.chunks(3).map(|c| v3(c[0], c[1], c[2])).collect::<Vec<Vec3>>();
        if r.u64("started")? == 0 {
            return Ok(());
        }
        let (x, v) = (unflat(r.f64s("x")?), unflat(r.f64s("v")?));
        if x.len() != self.segments + 1 || v.len() != x.len() {
            return Err(crate::contract::CheckpointError::Mismatch(format!("the restart file's dynamic line has {} nodes, this case's {}", x.len(), self.segments + 1)));
        }
        self.x = x;
        self.v = v;
        self.x0 = self.x.clone();
        self.v0 = self.v.clone();
        self.ten = vec![0.0; self.segments];
        self.t_committed = r.f64("t_committed")?;
        self.max_rise_rate = r.f64("max_rise_rate")?;
        let l = r.f64s("last")?;
        self.last = (l.len() == 2).then(|| (l[0], l[1]));
        Ok(())
    }
}

/// Solve A x = b (A row-major n×n, destroyed) by Gaussian elimination with partial pivoting.
fn solve_dense(a: &mut [f64], mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i * n + c].abs().total_cmp(&a[j * n + c].abs()))?;
        if !(a[p * n + c].abs() > 1e-300) {
            return None;
        }
        if p != c {
            for j in 0..n {
                a.swap(c * n + j, p * n + j);
            }
            b.swap(c, p);
        }
        let piv = a[c * n + c];
        for i in c + 1..n {
            let f = a[i * n + c] / piv;
            if f != 0.0 {
                for j in c..n {
                    a[i * n + j] -= f * a[c * n + j];
                }
                b[i] -= f * b[c];
            }
        }
    }
    for i in (0..n).rev() {
        let mut sum = b[i];
        for j in i + 1..n {
            sum -= a[i * n + j] * b[j];
        }
        b[i] = sum / a[i * n + i];
    }
    b.iter().all(|x| x.is_finite()).then_some(b)
}
