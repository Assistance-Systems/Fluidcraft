// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotating zones in free-surface runs: the frozen rotor (a rotating frame, "moving reference
//! frame", MRF) and the sliding mesh ([`super::sliding`]), on the mixture of the volume-of-fluid
//! solver ([`super::inter::TwoPhase`]), and the walls that turn.
//!
//! # The frozen rotor with a free surface
//!
//! In a zone that turns at the steady angular velocity Ω about an axis through `o` (r = x − o),
//! the mixture's momentum for the absolute velocity u, its continuity and the phase fraction
//! read, in the absolute-velocity form of the equations of a rotating frame (Ferziger, Perić and
//! Street 2020; ANSYS Fluent 12.0 Theory Guide 2009, ch. 2, "Flows with rotating reference
//! frames"; one fluid: [`crate::mrf`])
//!
//! ```text
//! ∂(ρu)/∂t + ∇·(ρ w ⊗ u) + ρ Ω × u = −∇p + ∇·τ + ρ g,     ∇·u = 0,     ∂α/∂t + ∇·(α w) = 0,
//! ```
//!
//! with w = u − Ω × r the velocity relative to the zone and ρ = α ρ_l + (1 − α) ρ_g the
//! mixture's density. Outside the zones Ω = 0 and these are the usual equations, so u is
//! continuous through the zone's surface without a change of frame. ∇·(Ω × r) = 0, so ∇·w = 0
//! too.
//!
//! **Which flux carries what.** The frame's flux is (Ω × r_f)·S_f on the faces inside the zone
//! and on the walls that turn with it, projected once so that it is divergence free in every
//! cell and zero through the zone's surface ([`crate::mrf::frame_flux`]). The phase fraction,
//! the mass flux of the momentum equation (built from the α fluxes), the turbulence and the
//! temperature are carried by the flux relative to the frame, F − F_frame (minus the mesh flux
//! on a moving mesh: [`TwoPhase::relative_flux`]); the pressure equation keeps the absolute flux.
//! Inside the zone α is therefore advected with the relative flux, outside with the absolute
//! one, and across the zone's surface, where the frame's flux is zero, with the one flux both
//! cells share: what leaves one cell enters the other, so every fluid's volume is conserved, and
//! the relative flux is divergence free in every cell, so α stays bounded.
//!
//! **The frame force on a mixture.** −ρ Ω × u is split into the Coriolis force on the relative
//! velocity and a centrifugal force with a potential (Ω × (Ω × r) = −∇φ, φ = ½ Ω² r⊥², r⊥ the
//! distance from the axis; Greenspan 1968, ch. 1):
//!
//! ```text
//! −ρ Ω × u = −ρ Ω × w + ρ ∇φ.
//! ```
//!
//! * The Coriolis force −ρ Ω × w enters as gravity does too: as a face flux, the force along
//!   the path from cell centre to cell centre, each half of it with its cell's mixture density
//!   and the relative velocity carried by the cell's gradient to the half's middle (the
//!   midpoint rule; [`TwoPhase::frame_coriolis_flux`]). With the centrifugal force below it
//!   adds up to −ρ Ω × u integrated along the path, exactly for a velocity that varies
//!   linearly, so that the two rigid states are exact: fluid at rest stays at rest in a frame
//!   without blades (the two cancel, as −ρ Ω × u = 0 there; a force per cell against a force
//!   per face would not cancel at the zone's surface, and it turned still water at a few cm/s
//!   per tenth of a second), and fluid that turns with the frame feels no Coriolis force. The
//!   force couples the velocity components, which share one matrix, so it is explicit: from the
//!   velocities of the step's start in the first pressure corrector and from the latest ones in
//!   the others (as the neighbours' terms of the matrix are), with the shift s = Ω² Δt on the
//!   diagonal and s u* in the source that cancels as the correctors converge (Patankar 1980,
//!   ch. 4: the source linearised with a negative slope). Each corrector then cuts the error of
//!   the explicit force by ΩΔt/√(1 + Ω²Δt²) < 1 at any time step.
//!   Along a zone's surface that the mesh follows in steps the frame's flux has to go past the corners,
//!   and it goes round slower than the frame, by a factor a ([`crate::mrf::rates`]; 1 elsewhere). What it
//!   takes away as it carries the velocity round is less there, so the force is −ρ Ω × (a u − Ω × r),
//!   which leaves −a ρ Ω × u of the two. With the whole force the water that left a zone lost swirl at
//!   its edge, or gained as much where the frame turned the other way: 14 % of r u_θ on cells of a
//!   seventeenth of the zone's radius, 7 % on cells half as large. Now it keeps it to 0.6 %.
//! * The centrifugal force ρ ∇φ is treated as gravity is: with ψ = g·x + φ the body forces
//!   are ρ ∇ψ, and both enter the pressure equation and the cell velocities as face fluxes with
//!   the pressure Laplacian's own face difference (a balanced force: Francois et al. 2006; the
//!   free-surface form of gravity: Rusche 2002, Damián 2013). Each side of a
//!   face takes its own density over its half of the face difference; in the level-surface form
//!   ([`super::inter::Settings::level_gravity`], the default with two fluids) the water of a cell
//!   that holds both fluids lies still under a level surface of ψ (a paraboloid
//!   h = h₀ + Ω² r⊥²/(2g) about a vertical axis) instead of a horizontal one, through the
//!   effective height η = h − φ/g. A fluid at rest in the rotating frame (u = Ω × r, w = 0)
//!   has no Coriolis force, and its pressure holds the centrifugal force exactly in one fluid;
//!   with a free surface, as exactly as the level of the cut cells is known. The faces of the
//!   zone's surface take the centrifugal force of the zone's half only.
//!
//! **The viscous stress.** The solver's momentum equation takes the viscous stress as ∇·(μ ∇u)
//! and leaves out ∇·(μ (∇u)ᵀ), which is zero where μ is uniform. A rigid rotation has no strain
//! and so no stress, but ∇·(μ ∇u) alone gives it one where μ changes, across a free surface that
//! is not level: a shear μΩ along the surface that drives the liquid round faster than its
//! container (by 7 % of Ω r in the tank of the tests). While anything turns the momentum equation
//! therefore takes the whole stress, (∇u)ᵀ·∇μ added explicitly ([`TwoPhase::transpose_stress`]);
//! runs where nothing turns keep the solver's form, bit for bit.
//!
//! **When it applies.** A frozen rotor is a steady approximation: the rotor stands in one
//! position and the flow in the zone is taken to be steady in its frame (Luo, Issa and Gosman
//! 1994; Fluent Theory Guide 2009, section 2.3.1). With a free surface that holds only where the
//! surface is steady in the frame: a zone kept clear of the surface (around an impeller deep
//! below it), or a surface round about the axis, which is steady in both frames (a closed tank
//! turning as a whole; the central vortex of an unbaffled tank, which Glover and Fitzpatrick
//! 2007 computed with the volume of fluid and a multiple reference frame). A surface the blades
//! disturb as they pass (a propeller near it, a baffled tank) needs the rotor to turn: a
//! sliding mesh, started from a frozen-rotor solution as Torré et al. (2007) started theirs. A
//! zone the surface crosses at the start is reported ([`VofRotation::warnings`]).
//!
//! # Sliding meshes
//!
//! A zone solved as a sliding mesh turns its cells every time step ([`super::sliding`],
//! [`TwoPhase::replace_mesh`]); it has no frame force and no frame flux. It is a rotor here for
//! the loads and the reports.
//!
//! # Walls that turn
//!
//! Walls that turn with a zone move at Ω × r (their relative flux is zero), walls that turn on
//! their own along themselves ([`crate::mrf::Rotation::plan`]). Their torque and shaft power are
//! reported per fluid ([`TwoPhase::rotor_loads`]), with the shear stress relative to the wall's
//! rigid rotation.
//!
//! Sources: J. H. Ferziger, M. Perić and R. L. Street, Computational Methods for Fluid Dynamics,
//! 4th ed., Springer, 2020. ANSYS Fluent 12.0 Theory Guide, ANSYS Inc., 2009, chapter 2 (the
//! absolute-velocity formulation, section 2.3.1 The Multiple Reference Frame Model). H. P.
//! Greenspan, The Theory of Rotating Fluids, Cambridge University Press, 1968. S. V. Patankar,
//! Numerical Heat Transfer and Fluid Flow, Hemisphere, 1980. M. M. Francois et al., A
//! balanced-force algorithm for continuous and sharp interfacial surface tension models within a
//! volume tracking framework, J. Comput. Phys. 213, 141–173, 2006. H. Rusche, Computational
//! fluid dynamics of dispersed two-phase flows at high phase fractions, PhD thesis, Imperial
//! College London, 2002. S. M. Damián, An extended mixture model for the simultaneous treatment
//! of short and long scale interfaces, PhD thesis, Universidad Nacional del Litoral, 2013. J. Y.
//! Luo, R. I. Issa and A. D. Gosman, Prediction of impeller-induced flows in mixing vessels using
//! multiple frames of reference, IChemE Symposium Series 136, 549–556, 1994. G. M. C. Glover and
//! J. J. Fitzpatrick, Modelling vortex formation in an unbaffled stirred tank reactor, Chemical
//! Engineering Journal 127(1–3), 11–22, 2007. J.-P. Torré, D. F.
//! Fletcher, T. Lasuye and C. Xuereb, Single and multiphase CFD approaches for modelling
//! partially baffled stirred vessels: comparison of experimental data with numerical
//! predictions, Chemical Engineering Science 62(22), 6246–6262, 2007.

// SolverError carries the issue list a user sees; it is built once per run, so its size does not matter
#![allow(clippy::result_large_err)]

use super::inter::TwoPhase;
use crate::field::ScalarField;
use crate::interface::case::SlidingZone;
use crate::mrf::Rotor;
use crate::{FvMesh, PatchKind, V3};
use fluidcraft_case::rotation::{RotatingMode, Spin};
use fluidcraft_case::setup::Region;
use fluidcraft_case::solver::SolverError;
use fluidcraft_case::zones::ZoneModel;
use fluidcraft_case::NodePath;
use fluidcraft_mesh::geom::{cross, dot};

/// No frame (a cell outside the frozen-rotor zones, or in one at rest).
const NONE: usize = usize::MAX;

/// A share of liquid in a frozen-rotor zone above which, and below one minus which, the free
/// surface is taken to cross it.
const CROSSING: f64 = 0.01;

/// How a rotating zone is solved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Treatment {
    /// A rotating frame: the mesh stays, the zone's flow is solved as the rotor sees it.
    FrozenRotor,
    /// The zone's cells turn every time step and slide along the rest at its interfaces.
    SlidingMesh,
}

impl Treatment {
    /// In plain words.
    pub fn label(self) -> &'static str {
        match self {
            Treatment::FrozenRotor => "frozen rotor (rotating frame)",
            Treatment::SlidingMesh => "sliding mesh (the zone's cells turn)",
        }
    }
}

/// A rotating zone of a free-surface run.
#[derive(Clone, Debug)]
pub struct RotorZone {
    pub name: String,
    pub spin: Spin,
    /// Its cells (the cells whose centres lie in its shape for a frozen rotor, the cells inside
    /// its interfaces for a sliding mesh).
    pub cells: Vec<usize>,
    pub treatment: Treatment,
    /// The largest net flux of the frame out of a cell after the projection, over the mean
    /// |frame flux| of a face ([`crate::mrf::RotatingZone::defect`]); zero for a sliding mesh.
    pub defect: f64,
}

/// The torque and power of a rotor in a free-surface run, split between the fluids by the
/// share of each in the cells beside its walls ([`TwoPhase::rotor_loads`]).
#[derive(Clone, Debug, PartialEq)]
pub struct VofRotorLoad {
    /// The rotating zone's name, or the wall's for a wall that turns on its own.
    pub name: String,
    /// It is a rotating zone (frozen rotor or sliding mesh) with its walls.
    pub zone: bool,
    pub rpm: f64,
    /// Torque of the fluid on the rotor's walls about its axis (right-handed), N·m: of the
    /// liquid, of the gas, and all of it.
    pub torque_liquid: f64,
    pub torque_gas: f64,
    pub torque: f64,
    /// Shaft power that keeps the rotor turning against that torque, −T ω, W (positive: the
    /// rotor drives the fluid): of the liquid, of the gas, and all of it.
    pub power_liquid: f64,
    pub power_gas: f64,
    pub power: f64,
    /// The share of the rotor's wall area wetted by the liquid (by the cells beside it).
    pub wetted: f64,
}

/// The rotating zones and turning walls of a free-surface run ([`TwoPhase::rotation`]).
#[derive(Clone, Debug, Default)]
pub struct VofRotation {
    pub zones: Vec<RotorZone>,
    /// The frozen-rotor zone (index into `zones`) of each cell, [`NONE`] outside them and in
    /// zones at rest.
    frame_of: Vec<usize>,
    /// The frames' flux through every face, positive out of the owner; empty without a frame
    /// that turns (then nothing in the step changes: a zone at rest gives the run without it,
    /// bit for bit).
    flux: Vec<f64>,
    /// How fast the frames' flux goes round in each cell, over how fast its frame does ([`crate::mrf::rates`]): 1 in cells of plane faces, but for those
    /// along a zone's surface that the mesh follows in steps.
    pub(super) rates: Vec<f64>,
    /// The walls that turn, by rotor (a zone with its walls, or a wall on its own).
    pub rotors: Vec<Rotor>,
    /// What building found that is likely wrong but does not stop the run.
    pub warnings: Vec<String>,
    /// Whether the free surface crossed each zone at the start (said then, in `warnings`).
    surface_at_start: Vec<bool>,
}

/// The diagonal shift s = Ω² Δt of the Coriolis force (see the module documentation).
fn shift(omega: f64, dt: f64) -> f64 {
    omega * omega * dt
}

impl VofRotation {
    /// Frozen-rotor frames on mesh `m`: each zone's name, rotation, cells and the boundary faces
    /// (index face − internal faces) of the walls that turn with it. A zone at rest is kept for
    /// the reports but gets no frame terms.
    pub fn frozen(m: &FvMesh, zones: Vec<(String, Spin, Vec<usize>, Vec<bool>)>) -> VofRotation {
        let n = m.n_cells();
        let mut rot = VofRotation { frame_of: vec![NONE; n], rates: vec![1.0; n], ..Default::default() };
        for (name, spin, cells, turning) in zones {
            let k = rot.zones.len();
            let mut defect = 0.0;
            if spin.omega != 0.0 && !cells.is_empty() {
                let mut inside = vec![false; n];
                for &c in &cells {
                    inside[c] = true;
                }
                let (flux, d) = crate::mrf::frame_flux(m, &spin, &inside, &turning);
                defect = d;
                cells.iter().zip(crate::mrf::rates(m, &spin, &cells, &flux)).for_each(|(&c, rate)| rot.rates[c] = rate);
                if rot.flux.is_empty() {
                    rot.flux = flux;
                } else {
                    rot.flux.iter_mut().zip(&flux).for_each(|(a, b)| *a += b);
                }
                for &c in &cells {
                    rot.frame_of[c] = k;
                }
            }
            rot.zones.push(RotorZone { name, spin, cells, treatment: Treatment::FrozenRotor, defect });
        }
        rot
    }

    /// Add a zone that turns as a sliding mesh (its cells, for the reports).
    pub fn add_sliding(&mut self, name: &str, spin: Spin, cells: Vec<usize>) {
        self.zones.push(RotorZone { name: name.to_string(), spin, cells, treatment: Treatment::SlidingMesh, defect: 0.0 });
    }

    /// Whether a frozen-rotor frame turns (and the step has frame terms).
    pub fn has_frames(&self) -> bool {
        !self.flux.is_empty()
    }

    /// Whether anything turns: a zone (frozen or sliding) or a wall. Then the momentum equation
    /// takes the whole viscous stress ([`TwoPhase::transpose_stress`]); with everything at rest
    /// the step is the one without rotating zones, bit for bit.
    pub fn turns(&self) -> bool {
        self.zones.iter().any(|z| z.spin.omega != 0.0 && !z.cells.is_empty()) || self.rotors.iter().any(|r| r.spin.omega != 0.0)
    }

    /// The frames' flux through every face (None without a frame that turns).
    pub fn frame_flux(&self) -> Option<&[f64]> {
        (!self.flux.is_empty()).then_some(self.flux.as_slice())
    }

    /// Take the frames' flux off `flux`, making it relative to the frames.
    pub fn relative(&self, flux: &mut [f64]) {
        for (r, f) in flux.iter_mut().zip(&self.flux) {
            *r -= f;
        }
    }

    /// The frozen-rotor zone that turns in cell `c`, if any.
    pub fn frame_of(&self, c: usize) -> Option<usize> {
        self.frame_of.get(c).copied().filter(|&k| k != NONE)
    }

    /// The centrifugal potential φ = ½ Ω² r⊥² of zone `k` at `x`, m²/s².
    pub fn potential(&self, k: usize, x: V3) -> f64 {
        let s = &self.zones[k].spin;
        let r = s.radius(x);
        0.5 * s.omega * s.omega * r * r
    }

    /// The centrifugal acceleration ∇φ = Ω² r⊥ of zone `k` at `x`, away from the axis, m/s².
    pub fn outwards(&self, k: usize, x: V3) -> V3 {
        let s = &self.zones[k].spin;
        cross(s.velocity(x), s.vector())
    }

    /// The shift of the Coriolis force, per unit volume: explicit part ρ s u* per component
    /// (N/m³) and implicit coefficient ρ s (kg/(m³·s)) in the cells of the frames that turn, with
    /// s = Ω² Δt, from the velocities `u` at the start of the step and the mixture densities
    /// `rho`; None without a frame that turns. The Coriolis force itself is a face flux
    /// ([`TwoPhase::frame_coriolis_flux`]).
    pub fn shift(&self, m: &FvMesh, u: &[ScalarField; 3], rho: &[f64], dt: f64) -> Option<([Vec<f64>; 3], Vec<f64>)> {
        if !self.has_frames() {
            return None;
        }
        let n = m.n_cells();
        let mut su = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
        let mut sp = vec![0.0; n];
        for c in 0..n {
            let Some(k) = self.frame_of(c) else { continue };
            let s = shift(self.zones[k].spin.omega, dt);
            for i in 0..3 {
                su[i][c] = rho[c] * s * u[i].cells[c];
            }
            sp[c] = rho[c] * s;
        }
        Some((su, sp))
    }

    /// Bring the shift's explicit part in `h` (component `i` of the momentum equation, per
    /// cell, volumes `vol`) from the step's start velocities `start` up to the latest velocities
    /// `u`, as the Coriolis force is brought up to date (see [`VofRotation::shift`]).
    #[allow(clippy::too_many_arguments)]
    pub fn shift_update(&self, u: &[ScalarField; 3], start: &[Vec<f64>; 3], rho: &[f64], dt: f64, i: usize, vol: &[f64], h: &mut [f64]) {
        if !self.has_frames() {
            return;
        }
        for c in 0..h.len() {
            let Some(k) = self.frame_of(c) else { continue };
            h[c] += vol[c] * rho[c] * shift(self.zones[k].spin.omega, dt) * (u[i].cells[c] - start[i][c]);
        }
    }

    /// The velocity relative to the rotors, u − Ω × r in the cells of every rotating zone (frozen
    /// or sliding) and u elsewhere.
    pub fn relative_velocity(&self, m: &FvMesh, u: &[ScalarField; 3]) -> Vec<V3> {
        let cc = m.mesh.cell_centres();
        let mut v: Vec<V3> = (0..m.n_cells()).map(|c| [u[0].cells[c], u[1].cells[c], u[2].cells[c]]).collect();
        for z in &self.zones {
            for &c in &z.cells {
                let w = z.spin.velocity(cc[c]);
                for i in 0..3 {
                    v[c][i] -= w[i];
                }
            }
        }
        v
    }

    /// The share of each zone's volume that holds liquid (`alpha` the liquid fraction).
    pub fn liquid_fractions(&self, m: &FvMesh, alpha: &[f64]) -> Vec<f64> {
        let vol = m.mesh.cell_volumes();
        self.zones
            .iter()
            .map(|z| {
                let total: f64 = z.cells.iter().map(|&c| vol[c]).sum();
                let liquid: f64 = z.cells.iter().map(|&c| alpha[c].clamp(0.0, 1.0) * vol[c]).sum();
                if total > 0.0 {
                    liquid / total
                } else {
                    0.0
                }
            })
            .collect()
    }

    /// The time step that turns the fastest sliding zone by
    /// [`crate::interface::case::DEGREES_PER_STEP`], s; None without a sliding zone that turns.
    pub fn sliding_time_step(&self) -> Option<f64> {
        let omega = self.zones.iter().filter(|z| z.treatment == Treatment::SlidingMesh).map(|z| z.spin.omega.abs()).fold(0.0, f64::max);
        (omega > 0.0).then(|| crate::interface::case::DEGREES_PER_STEP.to_radians() / omega)
    }

    /// Whether the free surface (liquid fractions `alpha`) crosses zone `k`: a cell of it is cut,
    /// or it holds both fluids.
    fn crossed(&self, m: &FvMesh, alpha: &[f64], k: usize) -> bool {
        let z = &self.zones[k];
        let f = self.liquid_fractions(m, alpha)[k];
        z.cells.iter().any(|&c| alpha[c] > CROSSING && alpha[c] < 1.0 - CROSSING) || (f > CROSSING && f < 1.0 - CROSSING)
    }

    /// What run `s` found at time `time` that deserves a word once (with a key for it): the free
    /// surface has reached a turning frozen-rotor zone it was clear of at the start.
    pub fn check(&self, s: &TwoPhase, time: f64) -> Vec<(String, String)> {
        let mut v = vec![];
        for (k, z) in self.zones.iter().enumerate() {
            if z.treatment != Treatment::FrozenRotor || z.spin.omega == 0.0 || self.surface_at_start.get(k).copied().unwrap_or(false) {
                continue;
            }
            if self.crossed(&s.m, &s.alpha.cells, k) {
                v.push((
                    format!("frozen.surface.{}", z.name),
                    format!(
                        "{}{} at t = {time:.4} s: a frozen rotor holds the surface as if all the fluid in the zone turned with it, which is right only for a surface steady in the zone's frame, one round about the axis; for a rotor near a surface it disturbs, keep the zone below the surface or make it a sliding mesh",
                        fluidcraft_case::rotation::NOTE_SURFACE_AT_FROZEN,
                        z.name
                    ),
                ));
            }
        }
        v
    }

    /// The zones and rotors in plain words for the run's notes: each zone's treatment and the
    /// share of it filled with liquid, each rotor's torque and shaft power in each fluid.
    pub fn report_lines(&self, s: &TwoPhase) -> Vec<String> {
        let mut v = vec![];
        let fill = self.liquid_fractions(&s.m, &s.alpha.cells);
        for (z, f) in self.zones.iter().zip(fill) {
            v.push(format!("rotating zone {} at {} rpm, {}: {:.1} % of its volume is liquid", z.name, rate(z.spin.rpm()), z.treatment.label(), 100.0 * f));
        }
        for l in s.rotor_loads() {
            let what = if l.zone { format!("rotating zone {}", l.name) } else { format!("wall {}", l.name) };
            v.push(format!(
                "{what} at {} rpm: torque of the fluid about the axis {} N·m (liquid {}, gas {}), shaft power {} W (liquid {}, gas {}), {:.0} % of its walls wetted",
                rate(l.rpm),
                sig(l.torque),
                sig(l.torque_liquid),
                sig(l.torque_gas),
                sig(l.power),
                sig(l.power_liquid),
                sig(l.power_gas),
                100.0 * l.wetted
            ));
        }
        v
    }
}

/// `x` to four significant digits.
fn sig(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    let digits = (3 - x.abs().log10().floor() as i32).max(0) as usize;
    format!("{x:.digits$}")
}

/// A rotation rate to four significant digits, without trailing zeros (60 rpm, 1.5 rpm).
fn rate(rpm: f64) -> String {
    let t = sig(rpm);
    match t.contains('.') {
        true => t.trim_end_matches('0').trim_end_matches('.').to_string(),
        false => t,
    }
}

fn err(message: impl Into<String>, node: &str, hint: &str) -> SolverError {
    SolverError { node: Some(NodePath(node.into())), hint: Some(hint.into()), ..SolverError::new(message) }
}

/// The rotating zones and turning walls of region `reg` (its node `node`) for free-surface run
/// `s`, built once the run has its start values: frozen-rotor zones become frames, a zone that
/// turns as a sliding mesh (`sliding`, glued already: [`super::sliding`]) a rotor whose cells
/// turn, and the walls that turn get their velocities ([`crate::mrf::Rotation::plan`]). `moving`:
/// the mesh moves with a body. None when nothing turns. Errors say what to change.
pub fn build(s: &mut TwoPhase, reg: &Region, sliding: Option<&SlidingZone>, node: &str, moving: bool) -> Result<Option<VofRotation>, SolverError> {
    let frozen: Vec<_> = reg
        .zones
        .iter()
        .filter_map(|z| match &z.model {
            ZoneModel::Rotating(r) if r.mode == RotatingMode::FrozenRotor => Some((z, r)),
            _ => None,
        })
        .collect();
    let turning_walls = reg.boundaries.iter().any(|b| b.motion.is_some());
    if frozen.is_empty() && sliding.is_none() && !turning_walls {
        return Ok(None);
    }
    if moving && (!frozen.is_empty() || sliding.is_some()) {
        let z = frozen.first().map_or_else(|| sliding.map_or(String::new(), |z| z.name.clone()), |(z, _)| z.name.clone());
        return Err(err(
            format!("rotating zone {z} is in a free-surface run whose mesh moves with a body: the two do not mix yet"),
            &format!("{node}/zones/{z}"),
            "fix the body (bodies: motion fixed), or model the rotor as a propeller disk (a zone with the actuator_disk model)",
        ));
    }
    let m = &s.m;
    let n = m.n_cells();
    let flat = m.mesh.patches().iter().any(|p| p.kind == PatchKind::Empty);
    let mut frames: Vec<(String, Spin, Vec<usize>)> = vec![];
    let mut owner = vec![NONE; n];
    for (z, r) in &frozen {
        let znode = format!("{node}/zones/{}", z.name);
        if let Some(p) = z.problem() {
            return Err(err(p, &znode, "fix the zone's settings"));
        }
        let spin = r.spin(&z.shape).ok_or_else(|| err(format!("zone {} has no rotation axis", z.name), &znode, "give the zone an axis, or make it a cylinder"))?;
        if flat && spin.axis[2].abs() < 1.0 - 1e-9 {
            return Err(err(
                format!("zone {} turns about an axis in the plane of a 2D mesh: in 2D the axis must point out of the plane (along z)", z.name),
                &znode,
                "set the axis to (0, 0, 1)",
            ));
        }
        let cells = crate::sources::cells_in(m, &z.shape);
        if cells.is_empty() {
            return Err(err(format!("rotating zone {} holds no cell centre", z.name), &znode, "make the zone larger or refine the mesh in it"));
        }
        for &c in &cells {
            if owner[c] != NONE {
                let other: &str = &frames[owner[c]].0;
                return Err(err(
                    format!("rotating zones {other} and {} overlap: a cell can turn with one frame only", z.name),
                    &znode,
                    "make the zones' shapes apart (a rotor's zone should only just enclose the rotor)",
                ));
            }
            owner[c] = frames.len();
        }
        frames.push((z.name.clone(), spin, cells));
    }
    let rotor = sliding.map(|z| z.rotor());
    let (plan, velocities) = crate::mrf::Rotation::plan(m, reg, rotor.as_ref()).map_err(|p| {
        let at = match &p.boundary {
            Some(b) => format!("{node}/boundaries/{b}"),
            None => node.to_string(),
        };
        err(p.message, &at, &p.hint)
    })?;
    // the walls that turn with each frame: their faces keep the frame's flux
    let ni = m.n_internal();
    let with_frames: Vec<(String, Spin, Vec<usize>, Vec<bool>)> = frames
        .into_iter()
        .map(|(name, spin, cells)| {
            let mut turning = vec![false; m.mesh.n_faces() - ni];
            for r in plan.rotors.iter().filter(|r| r.zone && r.name == name) {
                for p in m.mesh.patches().iter().filter(|p| r.patches.contains(&p.name)) {
                    for f in p.faces() {
                        turning[f - ni] = true;
                    }
                }
            }
            (name, spin, cells, turning)
        })
        .collect();
    let mut rot = VofRotation::frozen(m, with_frames);
    if let Some(z) = sliding {
        rot.add_sliding(&z.name, z.spin, (0..n).filter(|&c| z.inside()[c]).collect());
    }
    rot.rotors = plan.rotors;
    rot.warnings = plan.warnings;
    for z in rot.zones.iter().filter(|z| z.defect > 1e-6) {
        rot.warnings.push(format!(
            "the frame flux of rotating zone {} is not divergence free in every cell ({:.1e} of a face's frame flux is left): part of the zone is closed by a boundary that does not turn with it and is not a surface of revolution about its axis",
            z.name, z.defect
        ));
    }
    // a frozen rotor holds the free surface as if the fluid turned with the zone
    let fill = rot.liquid_fractions(m, &s.alpha.cells);
    rot.surface_at_start = (0..rot.zones.len()).map(|k| rot.crossed(m, &s.alpha.cells, k)).collect();
    for ((z, f), &crossed) in rot.zones.iter().zip(fill).zip(&rot.surface_at_start) {
        if z.treatment == Treatment::FrozenRotor && z.spin.omega != 0.0 && crossed {
            rot.warnings.push(format!(
                "the free surface crosses frozen-rotor zone {} at the start ({:.0} % of it is liquid): a frozen rotor holds the surface as if all the fluid in the zone turned with it, which is right only for a surface steady in the zone's frame, one round about the axis (a closed tank turning as a whole, the central vortex of an unbaffled tank); for a rotor near a surface it disturbs, keep the zone below the surface or make it a sliding mesh",
                z.name,
                100.0 * f
            ));
        }
    }
    // the walls' velocities, and the absolute flux through them
    let sf = s.m.mesh.face_areas().to_vec();
    for (f, v) in velocities {
        for i in 0..3 {
            s.u[i].boundary[f - ni] = v[i];
        }
        s.flux[f] = dot(v, sf[f]);
    }
    Ok(Some(rot))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_mesh::block::BlockMesh;

    fn cube() -> FvMesh {
        let mesh = BlockMesh::new([6, 6, 4], [-0.5, -0.5, 0.0], [1.0, 1.0, 0.5]).build().unwrap();
        FvMesh::new(mesh)
    }

    #[test]
    fn a_zone_at_rest_has_no_frame_terms() {
        let m = cube();
        let spin = Spin { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], omega: 0.0 };
        let nb = m.mesh.n_faces() - m.n_internal();
        let r = VofRotation::frozen(&m, vec![("Rotor".into(), spin, (0..m.n_cells()).collect(), vec![false; nb])]);
        assert!(!r.has_frames());
        assert!(r.frame_of(0).is_none());
        let mut flux = vec![1.0; m.mesh.n_faces()];
        r.relative(&mut flux);
        assert!(flux.iter().all(|f| *f == 1.0));
    }

    #[test]
    fn the_shift_cancels_once_solved_and_the_potential_is_half_omega_squared_r_squared() {
        let m = cube();
        let spin = Spin { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], omega: 2.0 };
        let nb = m.mesh.n_faces() - m.n_internal();
        let r = VofRotation::frozen(&m, vec![("Rotor".into(), spin, (0..m.n_cells()).collect(), vec![false; nb])]);
        assert!(r.has_frames());
        assert!(r.turns());
        let cc = m.mesh.cell_centres().to_vec();
        let mut u = [0, 1, 2].map(|i| ScalarField::uniform(&m, ["Ux", "Uy", "Uz"][i], 0.0, crate::field::Bc::Fixed));
        for c in 0..m.n_cells() {
            let v = spin.velocity(cc[c]);
            for i in 0..3 {
                u[i].cells[c] = v[i];
            }
        }
        let rho = vec![1000.0; m.n_cells()];
        let (su, sp) = r.shift(&m, &u, &rho, 0.01).unwrap();
        for c in 0..m.n_cells() {
            // s ρ u* − s ρ u = 0 once solved, with s = Ω² Δt
            assert!((sp[c] - 1000.0 * 4.0 * 0.01).abs() < 1e-9);
            for i in 0..3 {
                assert!((su[i][c] - sp[c] * u[i].cells[c]).abs() < 1e-9);
            }
        }
        // the potential is ½ Ω² r⊥²
        assert!((r.potential(0, [0.3, 0.4, 7.0]) - 0.5 * 4.0 * 0.25).abs() < 1e-12);
    }
}
