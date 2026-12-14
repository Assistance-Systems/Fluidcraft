// SPDX-License-Identifier: AGPL-3.0-or-later
//! The mixture (drift-flux) model in the pressure-based solver: one dispersed phase (bubbles,
//! sediment, droplets, dust) carried by the flow with a slip velocity of its own, the algebraic
//! slip mixture model of Manninen, Taivassalo & Kallio (1996), *On the mixture model for
//! multiphase flow*, VTT Publications 288, and Ishii & Hibiki (2011), *Thermo-Fluid Dynamics of
//! Two-Phase Flow*, 2nd ed., Springer, ch. 13 (the drift-flux model). The case side, the drag
//! laws and the formulas the advisor shares are in [`fluidcraft_case::mixture`]; [`case`]
//! builds a run from a case.
//!
//! The equations, per unit ρ_ref = ρ_c (the continuous fluid's density):
//!
//! ```text
//! ∂r/∂t + ∇·Φ = S_m                                   continuity, r = ρ_m/ρ_c, Φ = r u_m·S
//! ∂(r u_m)/∂t + ∇·(Φ u_m) = −∇p + ∇·(μ_eff/ρ_c ∇u_m) + (r − 1) g − ∇·D/ρ_c
//! ∂α/∂t + ∇·(α u_m) + ∇·(α u_Md) = ∇·(ν_t/Sc_t ∇α) + S_α  the dispersed volume fraction
//! ```
//!
//! with the mixture density ρ_m = α ρ_d + (1 − α) ρ_c, the mass-averaged velocity u_m, the
//! drift velocity of the dispersed phase u_Md = u_d − u_m = (1 − α) (ρ_c/ρ_m) u_dc and the drift
//! stress D = α (1 − α) (ρ_d ρ_c/ρ_m) u_dc u_dc (Manninen et al. 1996, for two phases). The
//! continuity equation and momentum run on the variable-density SIMPLEC of
//! [`crate::density`], with the density law [`crate::density::Law::Mixture`] and the mixture
//! viscosity ([`crate::density::ViscosityLaw::Mixture`]); buoyancy is balanced with the
//! pressure on the faces there, so a settled bed under clear water stays at rest.
//!
//! **The slip** u_dc = u_d − u_c follows from the local equilibrium of drag, buoyancy and the
//! mixture's acceleration (Manninen et al. 1996, the algebraic slip): one particle or bubble
//! moves through the continuous fluid at the terminal velocity of its drag law under the
//! acceleration a = g − Du_m/Dt (towards a for heavy particles, against it for bubbles), and a
//! crowd moves slower, by (1 − α)^(n−1) with the Richardson–Zaki exponent n (Richardson & Zaki
//! 1954): in a closed vessel, where the volume flux of the mixture is zero, the dispersed phase
//! then settles at u_t (1 − α)^n, Richardson & Zaki's correlation, and its flux is the batch
//! flux of Kynch's (1952) theory of sedimentation, α (1 − α)^n u_t. The slip is zero at the
//! packing limit: a packed bed takes no more particles.
//!
//! **The volume fraction** is advanced explicitly and conservatively, face flux by face flux,
//! so that what leaves one cell enters its neighbour and the dispersed phase is conserved to
//! round-off: the mixture's volume flux carries the upwind fraction, and the drift flux
//! f(α) (u_t·S), f(α) = α (1 − α) (ρ_c/ρ_m) (1 − α)^(n−1), is Godunov's flux of that
//! non-convex scalar flux function: its least value between the two cells' fractions when the
//! fraction rises in the direction of the slip, its largest when it falls (Osher 1984, *Riemann
//! solvers, the entropy condition, and difference approximations*, SIAM J. Numer. Anal. 21,
//! 217–235; LeVeque 2002, *Finite Volume Methods for Hyperbolic Problems*, Cambridge, §16.1).
//! Turbulence spreads the fraction with ν_t/Sc_t. Within a time step the update is sub-cycled
//! so that each sub-step keeps the scheme monotone (the convective, drift and diffusive rates
//! of a cell, times the sub-step, below half its volume): the fraction stays at or above zero,
//! and a sub-step can push a cell over the packing limit only by the tiny flux that still
//! reaches it just below. A transient step recomputes the fraction at the new time from the
//! old one in every outer iteration, with the latest fluxes, and the continuity equation takes
//! ∂r/∂t by Euler's formula as well ([`crate::density::VariableDensity::euler`]), so the mass
//! the dispersed phase moves is the mass the density gains. A steady run advances the fraction
//! in pseudo-time, a few sweeps of local steps per outer iteration.
//!
//! **Boundaries**: an inlet brings its fraction; an outlet lets the cell's fraction out and its
//! backflow fraction in; walls and symmetry planes let none through; a degassing boundary (a
//! slip wall: the liquid's free surface) lets the dispersed phase out with its own velocity,
//! α (1 − α)^(n−1) u_t·n, while the liquid does not cross it, and the mass that leaves is taken
//! from the cell next to it. Injections (aerators, spargers, feeds) put their volume flow into
//! their cells, as a source of the fraction and of mass.
//!
//! Written from the papers and books cited, not from any CFD code.

pub mod case;

use crate::field::Bc;
use crate::ops;
use crate::scalar::Transported;
use crate::simple::Simple;
use crate::{FvMesh, V3};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::field::FieldInfo;
use fluidcraft_case::mixture::{Injection, Slip};
use fluidcraft_mesh::geom::{dot, norm};

/// Name of the dispersed volume fraction among the flow's scalars and fields.
pub const FRACTION: &str = "Dispersed volume fraction";
/// A sub-step of the explicit update keeps (convective + drift + diffusive rate) × step below
/// this share of the cell's volume (one keeps the scheme monotone; half leaves a margin).
pub const COURANT: f64 = 0.5;
/// Most sub-steps of one update; a time step that needs more is cut to this many, with a note.
pub const MAX_SUBSTEPS: usize = 2000;
/// Pseudo-time sweeps per outer iteration of a steady run.
pub const STEADY_SWEEPS: usize = 4;
/// The acceleration the slip feels is held below this many times gravity (or 9.81 m/s²).
pub const MAX_ACCELERATION: f64 = 1000.0;
/// Standard gravity, m/s², the scale of the accelerations without gravity.
const G0: f64 = 9.80665;

/// What a boundary patch does with the dispersed phase.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PatchRole {
    /// Nothing crosses it (walls, symmetry planes and slip walls).
    Closed,
    /// The dispersed phase leaves with its slip, the continuous fluid does not (a slip wall).
    Degassing,
    /// The flow crosses it (inlets and outlets).
    Open,
    /// An empty patch of a 2D mesh.
    Empty,
}

/// An injection of the dispersed phase with the cells it feeds.
#[derive(Clone, Debug)]
pub struct Feed {
    pub injection: Injection,
    /// The cells and their shares of the injection (Σ = 1).
    pub cells: Vec<(usize, f64)>,
    /// Volume flow of the dispersed phase while it runs, m³/s.
    pub volume_flow: f64,
}

/// Volumes (m³) or volume flows (m³/s) of the dispersed phase through the boundaries and the
/// injections.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Budget {
    /// In through inlets, and back in through outlets.
    pub inlets: f64,
    /// Out through outlets (and inlets).
    pub outlets: f64,
    /// Out through degassing boundaries.
    pub degassing: f64,
    /// In by the injections.
    pub injected: f64,
}

impl Budget {
    fn plus(self, o: Budget) -> Budget {
        Budget { inlets: self.inlets + o.inlets, outlets: self.outlets + o.outlets, degassing: self.degassing + o.degassing, injected: self.injected + o.injected }
    }

    fn times(self, k: f64) -> Budget {
        Budget { inlets: self.inlets * k, outlets: self.outlets * k, degassing: self.degassing * k, injected: self.injected * k }
    }

    /// What comes in.
    pub fn into_domain(&self) -> f64 {
        self.inlets + self.injected
    }

    /// What goes out.
    pub fn out_of_domain(&self) -> f64 {
        self.outlets + self.degassing
    }

    fn to_vec(self) -> Vec<f64> {
        vec![self.inlets, self.outlets, self.degassing, self.injected]
    }

    fn from_slice(v: &[f64]) -> Budget {
        let g = |i: usize| v.get(i).copied().unwrap_or(0.0);
        Budget { inlets: g(0), outlets: g(1), degassing: g(2), injected: g(3) }
    }
}

/// The terminal velocity of one particle against the acceleration, tabulated in ln–ln (it goes
/// as a in the Stokes regime, √a in Newton's, a^¼ for distorted bubbles).
#[derive(Clone, Debug)]
struct Terminal {
    ln_a0: f64,
    step: f64,
    ln_u: Vec<f64>,
}

impl Terminal {
    /// Points per decade of acceleration.
    const PER_DECADE: usize = 20;

    fn new(slip: &Slip) -> Option<Terminal> {
        let g = if slip.gravity > 0.0 { slip.gravity } else { G0 };
        let (lo, decades) = (g * 1e-4, 7);
        let n = decades * Terminal::PER_DECADE + 1;
        let step = std::f64::consts::LN_10 / Terminal::PER_DECADE as f64;
        let mut ln_u = Vec::with_capacity(n);
        for k in 0..n {
            let a = lo * (k as f64 * step).exp();
            let u = slip.terminal(a);
            if !(u.is_finite() && u > 0.0) {
                return None;
            }
            ln_u.push(u.ln());
        }
        Some(Terminal { ln_a0: lo.ln(), step, ln_u })
    }

    /// Terminal velocity under acceleration `a`, m/s: interpolated in the table, in proportion
    /// to a below it (Stokes) and held at its end above it.
    fn at(&self, a: f64) -> f64 {
        if a.is_nan() || a <= 0.0 {
            return 0.0;
        }
        let x = (a.ln() - self.ln_a0) / self.step;
        let last = self.ln_u.len() - 1;
        if x <= 0.0 {
            return self.ln_u[0].exp() * a / self.ln_a0.exp();
        }
        if x >= last as f64 {
            return self.ln_u[last].exp();
        }
        let i = x.floor() as usize;
        let w = x - i as f64;
        ((1.0 - w) * self.ln_u[i] + w * self.ln_u[i + 1]).exp()
    }
}

/// The dispersed phase of a run: the slip law, the fraction's scalar, its boundaries and
/// injections, and the book-keeping of what comes in and goes out.
#[derive(Clone, Debug)]
pub struct DriftFlux {
    /// Both phases and the settings, resolved from the case.
    pub slip: Slip,
    /// Index of the volume fraction among the flow's scalars.
    pub scalar: usize,
    /// Gravity, m/s² (zero without).
    pub gravity: V3,
    /// The slip feels the mixture's acceleration as well as gravity.
    pub acceleration: bool,
    /// Turbulent Schmidt number of the dispersed phase.
    pub schmidt: f64,
    /// What each mesh patch does with the dispersed phase.
    pub roles: Vec<PatchRole>,
    pub feeds: Vec<Feed>,
    /// Pseudo-time sweeps per outer iteration of a steady run.
    pub sweeps: usize,
    /// Label of the dispersed phase ("Sand", "Air bubbles").
    pub label: String,
    terminal: Option<Terminal>,
    /// The fraction where the drift flux shape is largest, and its largest slope below the
    /// packing limit (for the sub-steps).
    peak: f64,
    slope: f64,
    /// The single particle's slip in every cell (not hindered), m/s.
    pub slip_cells: Vec<V3>,
    /// Sub-steps of the last update.
    pub substeps: usize,
    /// Whether an update needed more than [`MAX_SUBSTEPS`] sub-steps.
    pub cut: bool,
    /// Volume flows of the last update, m³/s (averaged over its time step).
    pub rates: Budget,
    /// Volumes since the start of a transient run, m³, of the finished time steps.
    pub totals: Budget,
    /// The step under way: its start time and its volumes so far.
    pending: Option<(f64, Budget)>,
    /// The dispersed volume in the domain at the start, m³.
    pub initial_volume: f64,
}

impl DriftFlux {
    /// The model for scalar `scalar` of a flow on mesh `m`, with the slip law `slip`: gravity
    /// alone sets the slip, no turbulent spreading (Sc_t 1 once there is turbulence), every
    /// patch closed and no injections until they are set.
    pub fn new(m: &FvMesh, slip: Slip, scalar: usize, label: &str) -> DriftFlux {
        // the drift flux shape: its peak and its largest slope (sampled) below the packing limit
        let k = 4000;
        let mut slope: f64 = 1.0;
        let top = slip.packing.min(1.0);
        let mut last = 0.0;
        for i in 1..k {
            let a = top * i as f64 / k as f64;
            let f = slip.flux_shape(a);
            slope = slope.max(((f - last) * k as f64 / top).abs());
            last = f;
        }
        DriftFlux {
            slip,
            scalar,
            gravity: [0.0; 3],
            acceleration: false,
            schmidt: fluidcraft_case::mixture::SCHMIDT_T,
            roles: vec![PatchRole::Closed; m.mesh.patches().len()],
            feeds: vec![],
            sweeps: STEADY_SWEEPS,
            label: label.into(),
            terminal: Terminal::new(&slip),
            peak: slip.flux_peak(),
            slope,
            slip_cells: vec![[0.0; 3]; m.n_cells()],
            substeps: 0,
            cut: false,
            rates: Budget::default(),
            totals: Budget::default(),
            pending: None,
            initial_volume: 0.0,
        }
    }

    /// Terminal velocity of one particle under acceleration `a`, m/s.
    pub fn terminal(&self, a: f64) -> f64 {
        self.terminal.as_ref().map_or(0.0, |t| t.at(a))
    }

    /// Godunov's flux of the drift, `s` f(α) with `s` the slip through the face (u_t·S, positive
    /// from the owner, whose fraction is `al`, to the neighbour, `ar`): the least value of
    /// s f between the two fractions when they rise in the direction of the face, the largest
    /// when they fall (f rises from zero to its peak and falls to zero at the packing limit).
    pub fn godunov(&self, s: f64, al: f64, ar: f64) -> f64 {
        if s == 0.0 {
            return 0.0;
        }
        let f = |a: f64| self.slip.flux_shape(a);
        let (lo, hi) = if al <= ar { (al, ar) } else { (ar, al) };
        let least = || f(lo).min(f(hi));
        let largest = || if lo <= self.peak && self.peak <= hi { f(self.peak) } else { f(lo).max(f(hi)) };
        match (al <= ar, s > 0.0) {
            (true, true) | (false, false) => s * least(),
            (true, false) | (false, true) => s * largest(),
        }
    }

    /// The slip of one particle in every cell from the latest flow: its terminal velocity
    /// under g − Du_m/Dt (or g alone), towards that acceleration for heavy particles and against
    /// it for light ones.
    pub fn update_slip(&mut self, flow: &Simple) {
        let m = &flow.m;
        let n = m.n_cells();
        let acc: Option<Vec<V3>> = self.acceleration.then(|| {
            let grads: Vec<Vec<V3>> = (0..3).map(|i| crate::grad::least_squares(m, &flow.u[i])).collect();
            let dt = flow.transient.as_ref().map(|t| t.dt);
            (0..n)
                .map(|c| {
                    let u = [flow.u[0].cells[c], flow.u[1].cells[c], flow.u[2].cells[c]];
                    [0, 1, 2].map(|i| {
                        let conv = dot(u, grads[i][c]);
                        let ddt = match (dt, flow.u[i].old.as_ref()) {
                            (Some(dt), Some(old)) => (u[i] - old[c]) / dt,
                            _ => 0.0,
                        };
                        conv + ddt
                    })
                })
                .collect()
        });
        let g_ref = if norm(self.gravity) > 0.0 { norm(self.gravity) } else { G0 };
        let cap = MAX_ACCELERATION * g_ref;
        let sign = if self.slip.rho_d >= self.slip.rho_c { 1.0 } else { -1.0 };
        for c in 0..n {
            let a = match &acc {
                Some(acc) => [0, 1, 2].map(|i| self.gravity[i] - acc[c][i]),
                None => self.gravity,
            };
            let mag = norm(a);
            self.slip_cells[c] = if mag > 1e-12 && self.slip.rho_d != self.slip.rho_c {
                let u = self.terminal(mag.min(cap));
                a.map(|x| sign * u * x / mag)
            } else {
                [0.0; 3]
            };
        }
    }

    /// The drift stress's force on every cell over ρ_ref (m⁴/s², per cell): −Σ_f D_f·S_f / ρ_c
    /// with D = α (1 − α) (ρ_d ρ_c/ρ_m) u_dc u_dc, linear between the cells on the faces and the
    /// cell's own on boundary faces (a uniform suspension feels none).
    pub fn drift_stress(&self, m: &FvMesh, scalars: &[Transported]) -> Vec<V3> {
        let a = &scalars[self.scalar].field.cells;
        let s = &self.slip;
        let k: Vec<f64> = a
            .iter()
            .map(|&al| {
                let al = al.clamp(0.0, 1.0);
                let h = s.hindrance(al);
                al * (1.0 - al) * s.rho_d / s.mixture_density(al) * h * h
            })
            .collect();
        let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
        let ni = m.n_internal();
        let mut out = vec![[0.0; 3]; m.n_cells()];
        // k u (u·S) in cell c through face f
        let t = |c: usize, f: usize| {
            let u = self.slip_cells[c];
            let us = k[c] * dot(u, sf[f]);
            u.map(|x| x * us)
        };
        for f in 0..m.mesh.n_faces() {
            let (p, w) = (own[f], if f < ni { m.weight[f] } else { 1.0 });
            let tp = t(p, f);
            let v = if f < ni {
                let tn = t(nb[f], f);
                [0, 1, 2].map(|i| w * tp[i] + (1.0 - w) * tn[i])
            } else {
                tp
            };
            for i in 0..3 {
                out[p][i] -= v[i];
                if f < ni {
                    out[nb[f]][i] += v[i];
                }
            }
        }
        out
    }

    /// The face fluxes of the dispersed volume (m³/s, out of the owner) for fractions `a`:
    /// convection with the mixture's volume flux `phi`, the drift through the slips `s`, and the
    /// turbulent diffusion with face coefficients `k` (Γ |S|/d_n).
    #[allow(clippy::too_many_arguments)]
    fn face_fluxes(&self, m: &FvMesh, field: &Transported, a: &[f64], phi: &[f64], s: &[f64], k: &[f64], out: &mut [f64]) {
        let (own, nb) = (m.mesh.owner(), m.mesh.neighbour());
        let ni = m.n_internal();
        for f in 0..ni {
            let (p, q) = (own[f], nb[f]);
            let up = if phi[f] >= 0.0 { a[p] } else { a[q] };
            out[f] = up * phi[f] + self.godunov(s[f], a[p], a[q]) + k[f] * (a[p] - a[q]);
        }
        for f in ni..m.mesh.n_faces() {
            let b = f - ni;
            let patch = m.face_patch[b];
            let p = own[f];
            out[f] = match self.roles[patch] {
                PatchRole::Closed | PatchRole::Empty => 0.0,
                // out with the dispersed phase's own velocity, α (1 − α)^(n−1) u_t·n
                PatchRole::Degassing => {
                    if s[f] > 0.0 {
                        a[p] * self.slip.hindrance(a[p]) * s[f]
                    } else {
                        0.0
                    }
                }
                PatchRole::Open => {
                    let ghost = if field.field.bcs[patch] == Bc::Fixed {
                        field.field.boundary[b]
                    } else if phi[f] < 0.0 {
                        field.backflow[patch].unwrap_or(a[p])
                    } else {
                        a[p]
                    };
                    let conv = if phi[f] >= 0.0 { a[p] * phi[f] } else { ghost * phi[f] };
                    conv + self.godunov(s[f], a[p], ghost)
                }
            };
        }
    }

    /// Advance the volume fraction with the flow's latest fluxes (`conv`: the mixture's volume
    /// flux relative to a rotating frame, as momentum is carried), set the mass the injections
    /// and the degassing boundaries add and take, and return the residual: the change of the
    /// fraction since the last outer iteration, relative to the dispersed volume.
    pub fn advance(&mut self, flow: &mut Simple, conv: &[f64]) -> f64 {
        self.update_slip(flow);
        let m = &flow.m;
        let (n, ni, nf) = (m.n_cells(), m.n_internal(), m.mesh.n_faces());
        let vol = m.mesh.cell_volumes();
        let (own, nb, sf) = (m.mesh.owner(), m.mesh.neighbour(), m.mesh.face_areas());
        // the single particle's slip through every face
        let s: Vec<f64> = (0..nf)
            .map(|f| {
                let u = if f < ni {
                    let w = m.weight[f];
                    let (p, q) = (self.slip_cells[own[f]], self.slip_cells[nb[f]]);
                    [0, 1, 2].map(|i| w * p[i] + (1.0 - w) * q[i])
                } else {
                    self.slip_cells[own[f]]
                };
                dot(u, sf[f])
            })
            .collect();
        // turbulent diffusion between the cells, Γ |S| / d_n
        let k: Vec<f64> = match &flow.turbulence {
            Some(t) => {
                let gamma = ops::interpolate(m, &t.nut().iter().map(|v| v / self.schmidt).collect::<Vec<f64>>());
                (0..nf)
                    .map(|f| {
                        if f >= ni {
                            return 0.0;
                        }
                        let a = norm(sf[f]);
                        let dn = (dot(m.delta[f], sf[f]) / a).abs().max(1e-300);
                        gamma[f].max(0.0) * a / dn
                    })
                    .collect()
            }
            None => vec![0.0; nf],
        };
        // how fast each cell's content can change: Σ (|φ| + slope |s| + k) over its faces
        let mut rate = vec![0.0; n];
        for f in 0..nf {
            let open = f < ni || matches!(self.roles[m.face_patch[f - ni]], PatchRole::Open | PatchRole::Degassing);
            if !open {
                continue;
            }
            let r = conv[f].abs() + self.slope * s[f].abs() + k[f];
            rate[own[f]] += r;
            if f < ni {
                rate[nb[f]] += r;
            }
        }
        // the injections' volume per unit time in every cell, m³/s
        let steady = flow.transient.is_none();
        let (t0, dt) = flow.transient.as_ref().map_or((0.0, 1.0), |t| (t.time, t.dt));
        let mut feed = vec![0.0; n];
        let mut injected = 0.0;
        for fd in &self.feeds {
            let q = fd.volume_flow * fd.injection.share(t0, t0 + dt, steady);
            if q <= 0.0 {
                continue;
            }
            injected += q;
            for &(c, w) in &fd.cells {
                feed[c] += q * w;
            }
        }
        let field = &flow.scalars[self.scalar];
        let before = field.field.cells.clone();
        let mut a = match (&flow.transient, &field.field.old) {
            (Some(_), Some(old)) => old.clone(),
            _ => before.clone(),
        };
        let mut fx = vec![0.0; nf];
        let mut budget = Budget::default();
        let mut sink = vec![0.0; n];
        let (steps, h): (usize, Vec<f64>) = if steady {
            // local pseudo-time steps
            (self.sweeps.max(1), (0..n).map(|c| if rate[c] > 0.0 { COURANT * vol[c] / rate[c] } else { 0.0 }).collect())
        } else {
            let worst = (0..n).map(|c| dt * rate[c] / (COURANT * vol[c])).fold(0.0, f64::max);
            let wanted = worst.ceil().max(1.0);
            self.cut = wanted > MAX_SUBSTEPS as f64;
            let steps = (wanted as usize).min(MAX_SUBSTEPS);
            (steps, vec![dt / steps as f64; n])
        };
        self.substeps = steps;
        for step in 0..steps {
            self.face_fluxes(m, field, &a, conv, &s, &k, &mut fx);
            let last = step + 1 == steps;
            let mut change = vec![0.0; n];
            for f in 0..nf {
                change[own[f]] -= fx[f];
                if f < ni {
                    change[nb[f]] += fx[f];
                    continue;
                }
                // what crosses the boundaries, as a volume over the step (transient) or the last
                // sweep's flow (steady)
                let w = if steady {
                    if !last {
                        continue;
                    }
                    1.0
                } else {
                    h[own[f]]
                };
                let v = fx[f] * w;
                match self.roles[m.face_patch[f - ni]] {
                    PatchRole::Degassing => {
                        budget.degassing += v;
                        sink[own[f]] += v;
                    }
                    PatchRole::Open if v >= 0.0 => budget.outlets += v,
                    PatchRole::Open => budget.inlets -= v,
                    _ => {}
                }
            }
            for c in 0..n {
                a[c] += h[c] * (change[c] + feed[c]) / vol[c];
            }
        }
        budget.injected = if steady { injected } else { injected * dt };
        // flows per unit time
        let per_time = if steady { 1.0 } else { 1.0 / dt };
        self.rates = budget.times(per_time);
        let sink_rate: Vec<f64> = sink.iter().map(|v| v * per_time).collect();
        if !steady {
            match self.pending {
                Some((t, done)) if t != t0 => self.totals = self.totals.plus(done),
                _ => {}
            }
            self.pending = Some((t0, budget));
        }
        // the residual: the change since the last iteration against the dispersed volume
        let held: f64 = a.iter().zip(vol).map(|(x, v)| x.abs() * v).sum();
        let total: f64 = vol.iter().sum();
        let moved: f64 = a.iter().zip(&before).zip(vol).map(|((x, y), v)| (x - y).abs() * v).sum();
        let residual = moved / (held + 1e-6 * total);
        // the new fraction and its boundary values (outlets: backflow where the flow turns in)
        let flux = flow.flux.clone();
        let t = &mut flow.scalars[self.scalar];
        t.field.cells = a;
        t.field.update_boundary(&flow.m, None);
        for (k, patch) in flow.m.mesh.patches().iter().enumerate() {
            let Some(v) = t.backflow[k] else { continue };
            for f in patch.faces() {
                if flux[f] < 0.0 {
                    t.field.boundary[f - ni] = v;
                }
            }
        }
        t.residual = residual;
        // mass in by the injections and out through the degassing boundaries, over ρ_ref
        if let Some(d) = flow.density.as_mut() {
            let r_d = self.slip.rho_d / d.rho_ref;
            let vol = flow.m.mesh.cell_volumes();
            for c in 0..n {
                d.mass_source[c] = r_d * (feed[c] - sink_rate[c]) / vol[c];
            }
        }
        residual
    }

    /// Volumes of the dispersed phase since the start (transient: the finished steps and the
    /// one under way), m³; steady: the last flows, m³/s.
    pub fn balance(&self) -> Budget {
        match self.pending {
            Some((_, b)) => self.totals.plus(b),
            None => self.totals,
        }
    }

    /// Dispersed volume in the domain, m³.
    pub fn volume(&self, flow: &Simple) -> f64 {
        let a = &flow.scalars[self.scalar].field.cells;
        a.iter().zip(flow.m.mesh.cell_volumes()).map(|(x, v)| x * v).sum()
    }

    /// Fields for scenes and reports: the slip (hindered), the dispersed phase's velocity, the
    /// mixture's density and viscosity.
    pub fn fields(&self, flow: &Simple) -> Vec<(FieldInfo, Vec<f64>)> {
        let info = |name: &str, unit: &str, components: usize| FieldInfo { name: name.into(), unit: unit.into(), components };
        let a = &flow.scalars[self.scalar].field.cells;
        let s = &self.slip;
        let n = flow.m.n_cells();
        let mut slip = Vec::with_capacity(3 * n);
        let mut ud = Vec::with_capacity(3 * n);
        for (c, (ac, sc)) in a.iter().zip(&self.slip_cells).enumerate().take(n) {
            let al = ac.clamp(0.0, 1.0);
            let h = s.hindrance(al);
            // u_d = u_m + (1 − α) (ρ_c/ρ_m) u_dc
            let drift = (1.0 - al) * s.rho_c / s.mixture_density(al) * h;
            for (i, si) in sc.iter().enumerate() {
                slip.push(h * si);
                ud.push(flow.u[i].cells[c] + drift * si);
            }
        }
        let mut out = vec![(info("Slip velocity", "m/s", 3), slip), (info("Dispersed phase velocity", "m/s", 3), ud)];
        if let Some(d) = &flow.density {
            out.push((info("Mixture density", "kg/m³", 1), d.density()));
            out.push((info("Mixture viscosity", "Pa·s", 1), d.mu.iter().map(|m| m * d.rho_ref).collect()));
        }
        out
    }

    /// Write the state the next iterations depend on: the density (cells, old levels, mass
    /// fluxes), the slip, and the book-keeping.
    pub fn save(&self, flow: &Simple, w: &mut Writer) {
        if let Some(d) = &flow.density {
            w.f64s("mixture.density.r", &d.cells);
            w.f64s("mixture.density.mass_flux", &d.mass_flux);
            w.f64s("mixture.density.mass_source", &d.mass_source);
            if let Some(o) = &d.old {
                w.f64s("mixture.density.old", o);
            }
            if let Some(o) = &d.old_old {
                w.f64s("mixture.density.old_old", o);
            }
        }
        w.f64s("mixture.slip", &self.slip_cells.iter().flatten().copied().collect::<Vec<f64>>());
        // the step under way is finished when a checkpoint is written
        w.f64s("mixture.totals", &self.balance().to_vec());
        w.f64("mixture.initial_volume", self.initial_volume);
    }

    /// Read what [`DriftFlux::save`] wrote, after the scalars and fluxes are back (a checkpoint
    /// without it starts the density from the fraction).
    pub fn load(&mut self, flow: &mut Simple, r: &mut Reader) -> Result<(), CheckpointError> {
        let (m, scalars, flux) = (&flow.m, &flow.scalars, &flow.flux);
        let Some(d) = flow.density.as_mut() else { return Ok(()) };
        d.update(m, scalars, 1.0);
        if r.has("mixture.density.r") {
            r.f64s_into("mixture.density.r", &mut d.cells)?;
            r.f64s_into("mixture.density.mass_flux", &mut d.mass_flux)?;
            r.f64s_into("mixture.density.mass_source", &mut d.mass_source)?;
            d.old = if r.has("mixture.density.old") { Some(r.f64s("mixture.density.old")?) } else { None };
            d.old_old = if r.has("mixture.density.old_old") { Some(r.f64s("mixture.density.old_old")?) } else { None };
            let ni = m.n_internal();
            let mut faces = ops::interpolate(m, &d.cells);
            faces[ni..].copy_from_slice(&d.boundary);
            d.faces = faces;
        } else {
            d.reset_mass_flux(flux);
        }
        if r.has("mixture.slip") {
            let v = r.f64s("mixture.slip")?;
            if v.len() == 3 * self.slip_cells.len() {
                for (c, u) in self.slip_cells.iter_mut().enumerate() {
                    *u = [v[3 * c], v[3 * c + 1], v[3 * c + 2]];
                }
            }
        }
        if r.has("mixture.totals") {
            self.totals = Budget::from_slice(&r.f64s("mixture.totals")?);
            self.pending = None;
        }
        if r.has("mixture.initial_volume") {
            self.initial_volume = r.f64("mixture.initial_volume")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::mixture::{MixtureViscosity, SlipLaw, PACKING_LIMIT, SAND_DENSITY, WATER_AIR_TENSION};

    fn sand() -> Slip {
        Slip {
            law: SlipLaw::SchillerNaumann,
            diameter: 1e-4,
            rho_c: 998.2,
            mu_c: 1.002e-3,
            rho_d: SAND_DENSITY,
            mu_d: f64::INFINITY,
            fluid: false,
            surface_tension: WATER_AIR_TENSION,
            gravity: 9.80665,
            exponent: Some(4.65),
            packing: PACKING_LIMIT,
            viscosity: MixtureViscosity::IshiiZuber,
        }
    }

    #[test]
    fn terminal_table_follows_the_drag_law() {
        let s = sand();
        let t = Terminal::new(&s).unwrap();
        for a in [0.01, 0.5, 9.80665, 37.0, 2000.0] {
            let exact = s.terminal(a);
            assert!((t.at(a) / exact - 1.0).abs() < 2e-3, "{a}: {} {exact}", t.at(a));
        }
        // in proportion to a below the table
        let tiny = 9.80665e-6;
        assert!((t.at(tiny) / s.terminal(tiny) - 1.0).abs() < 1e-3);
        assert_eq!(t.at(0.0), 0.0);
    }

    /// Godunov's flux of the drift: the batch flux of a uniform suspension, nothing into a
    /// packed cell, nothing out of clear liquid, and the peak where a shock spans it.
    #[test]
    fn godunov_flux_of_the_drift() {
        let mesh = fluidcraft_mesh::block::BlockMesh::new_2d(1, 2, [0.0, 0.0], [1.0, 1.0], 0.1).build().unwrap();
        let m = FvMesh::new(mesh);
        let d = DriftFlux::new(&m, sand(), 0, "Sand");
        let s = &d.slip;
        // a uniform suspension: s f(α)
        assert!((d.godunov(-2.0, 0.1, 0.1) + 2.0 * s.flux_shape(0.1)).abs() < 1e-15);
        // settling into a packed cell below (the slip points from the owner above to the
        // neighbour below): nothing goes in
        assert_eq!(d.godunov(1.0, 0.3, PACKING_LIMIT), 0.0);
        // clear liquid above a suspension (slip downwards from the clear owner): nothing
        assert_eq!(d.godunov(1.0, 0.0, 0.3), 0.0);
        // a suspension above clear liquid lets out its own flux
        assert!((d.godunov(1.0, 0.1, 0.0) - s.flux_shape(0.1)).abs() < 1e-15);
        // a dense owner over clear liquid passes the largest flux, at the peak
        let big = d.godunov(1.0, 0.5, 0.0);
        assert!((big - s.flux_shape(d.peak)).abs() < 1e-15 && big > s.flux_shape(0.5));
        assert!(d.slope >= 1.0);
    }
}
