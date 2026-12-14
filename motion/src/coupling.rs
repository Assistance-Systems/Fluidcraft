// SPDX-License-Identifier: AGPL-3.0-or-later
//! WP-MOT-03: implicit fluid–body coupling (Implisitt kobling / STAR: implicit DFBI,
//! Fluent: implicit six-DOF update).
//!
//! In each time step the flow solver and the body exchange loads and motion several times
//! (sub-iterations, which the FV solver merges with its outer iterations) until both agree.
//! The loads handed to the body are relaxed with Aitken's Δ² method (Irons & Tuck 1969;
//! Küttler & Wall 2008), which is what makes water entry stable: when the added mass of the
//! water is comparable to or larger than the body's own mass, the simple explicit exchange
//! diverges.
//!
//! The relaxation works on accelerations (loads divided by mass and inertia), so forces and
//! moments are weighed in the same units.

use crate::contract::{BodyLoads, CheckpointError, Checkpointable, Input, MotionModel, Reader, Resolved, Writer};
use crate::sixdof::SixDof;
use crate::state::{loads_array, loads_from_array, Kinematics};
use serde::{Deserialize, Serialize};

/// How the body and the flow exchange loads within a time step.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum CouplingMode {
    /// Once per time step (cheap; only safe for heavy bodies in light fluid, e.g. in air).
    Explicit,
    /// Sub-iterations with Aitken relaxation until loads and motion agree.
    Implicit,
}

/// Settings of the implicit coupling, all with defaults that work for water entry.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct CouplingSettings {
    pub mode: CouplingMode,
    /// Relative change of the body acceleration below which the step counts as converged.
    pub tolerance: f64,
    pub max_iterations: usize,
    /// Relaxation of the first sub-iteration; Aitken adapts it afterwards.
    pub initial_relaxation: f64,
    /// Bounds for the Aitken factor.
    pub min_relaxation: f64,
    pub max_relaxation: f64,
}

impl Default for CouplingSettings {
    fn default() -> Self {
        CouplingSettings { mode: CouplingMode::Implicit, tolerance: 1e-4, max_iterations: 30, initial_relaxation: 0.5, min_relaxation: 0.01, max_relaxation: 1.0 }
    }
}

/// Ratio of added to body mass above which FluidCraft switches on the implicit coupling.
pub const IMPLICIT_ADDED_MASS_RATIO: f64 = 0.3;

/// Picks explicit or implicit coupling from an estimate of the added mass and says why.
///
/// The added mass is estimated as C_a · ρ_fluid · V_body with C_a = 1 (a deliberately high
/// value; a sphere has 0.5, a flat plate entering water more). Explicit exchange is unstable
/// when the added mass exceeds the body mass and loses accuracy well before, so the switch is
/// at m_a / m ≥ 0.3.
pub fn choose_coupling(body_mass: f64, body_volume: f64, fluid_density: f64) -> Resolved<CouplingMode> {
    let ma = fluid_density * body_volume;
    let ratio = ma / body_mass;
    let mode = if ratio >= IMPLICIT_ADDED_MASS_RATIO { CouplingMode::Implicit } else { CouplingMode::Explicit };
    let rule = match mode {
        CouplingMode::Implicit => format!(
            "implicit: the water the body pushes aside weighs about {:.0} % of the body (added mass ≈ ρ·V = {:.0} kg vs {:.0} kg); \
             with a once-per-step exchange the motion would oscillate and blow up, so loads and motion are iterated each step",
            ratio * 100.0,
            ma,
            body_mass
        ),
        CouplingMode::Explicit => format!("explicit: the added mass (≈ {ma:.3} kg) is small next to the body mass ({body_mass:.3} kg), one exchange per step is enough"),
    };
    Resolved::auto(
        mode,
        "motion.coupling.added_mass",
        rule,
        vec![
            Input::new("body mass", format!("{body_mass} kg")),
            Input::new("body volume", format!("{body_volume} m³")),
            Input::new("fluid density", format!("{fluid_density} kg/m³")),
            Input::new("switch ratio m_a/m", IMPLICIT_ADDED_MASS_RATIO),
        ],
    )
}

/// Aitken-relaxed load exchange for one body. Use per time step:
/// `begin_step()`, then per sub-iteration `relax(fluid_loads)` → `body.correct(..)`.
#[derive(Clone, Debug)]
pub struct AitkenCoupler {
    pub settings: CouplingSettings,
    /// Scales loads into accelerations: [1/m ×3, 1/I_ref ×3].
    scale: [f64; 6],
    relaxation: f64,
    input: Option<[f64; 6]>,
    prev_residual: Option<[f64; 6]>,
    pub iteration: usize,
    /// Scaled residual norm of the last sub-iteration.
    pub residual: f64,
    pub converged: bool,
}

fn dot6(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

impl AitkenCoupler {
    /// `inertia_ref` is a representative moment of inertia (e.g. the mean principal moment).
    pub fn new(settings: CouplingSettings, mass: f64, inertia_ref: f64) -> AitkenCoupler {
        let (a, b) = (1.0 / mass, 1.0 / inertia_ref);
        AitkenCoupler {
            settings,
            scale: [a, a, a, b, b, b],
            relaxation: settings.initial_relaxation,
            input: None,
            prev_residual: None,
            iteration: 0,
            residual: 0.0,
            converged: false,
        }
    }

    /// Start a new time step; the loads given to the body last step are the starting guess.
    pub fn begin_step(&mut self) {
        self.prev_residual = None;
        self.iteration = 0;
        self.converged = false;
        self.relaxation = self.relaxation.clamp(self.settings.min_relaxation, self.settings.max_relaxation);
    }

    /// Given the loads the flow solver computed for the current trial motion, return the loads
    /// to hand to `MotionModel::correct` and whether the step has converged.
    pub fn relax(&mut self, fluid: &BodyLoads) -> (BodyLoads, bool) {
        let f = loads_array(fluid);
        let s = self.scale;
        let fs: [f64; 6] = std::array::from_fn(|k| f[k] * s[k]);
        if self.settings.mode == CouplingMode::Explicit {
            self.input = Some(fs);
            self.converged = true;
            self.iteration += 1;
            return (*fluid, true);
        }
        let x = match self.input {
            None => {
                self.input = Some(fs);
                self.iteration = 1;
                self.residual = f64::INFINITY;
                return (*fluid, false);
            }
            Some(x) => x,
        };
        let r: [f64; 6] = std::array::from_fn(|k| fs[k] - x[k]);
        if let Some(rp) = self.prev_residual {
            let d: [f64; 6] = std::array::from_fn(|k| r[k] - rp[k]);
            let dd = dot6(&d, &d);
            if dd > 0.0 {
                self.relaxation = (-self.relaxation * dot6(&rp, &d) / dd).clamp(self.settings.min_relaxation, self.settings.max_relaxation);
            }
        } else if self.iteration <= 1 {
            self.relaxation = self.settings.initial_relaxation;
        }
        let rn = dot6(&r, &r).sqrt();
        let refn = dot6(&fs, &fs).sqrt().max(1.0); // ≥ 1 m/s² so a body at rest still converges
        self.residual = rn / refn;
        self.iteration += 1;
        self.converged = self.residual <= self.settings.tolerance;
        let nx: [f64; 6] = std::array::from_fn(|k| x[k] + self.relaxation * r[k]);
        self.input = Some(nx);
        self.prev_residual = Some(r);
        (loads_from_array(std::array::from_fn(|k| nx[k] / s[k])), self.converged)
    }

    pub fn relaxation(&self) -> f64 {
        self.relaxation
    }

    /// Whether the step should stop iterating (converged or out of iterations).
    pub fn done(&self) -> bool {
        self.converged || self.iteration >= self.settings.max_iterations
    }
}

impl Checkpointable for AitkenCoupler {
    fn save(&self, w: &mut Writer) {
        w.f64("relaxation", self.relaxation);
        if let Some(x) = &self.input {
            w.f64s("input", x);
        }
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.relaxation = r.f64("relaxation")?;
        self.input = if r.has("input") {
            let mut x = [0.0; 6];
            r.f64s_into("input", &mut x)?;
            Some(x)
        } else {
            None
        };
        self.prev_residual = None;
        Ok(())
    }
}

/// Outcome of one coupled time step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StepReport {
    pub iterations: usize,
    pub residual: f64,
    pub converged: bool,
    pub state: Kinematics,
}

/// Run one coupled time step with a closure standing in for the flow solver (it gets the
/// trial motion and returns the fluid loads). The FV solver does the same through
/// `fluidcraft_case::solver::step_coupled`; this helper is for analytic load models, tests and
/// the motion preview. Without a coupler the loads are applied once (explicit).
pub fn coupled_step(body: &mut SixDof, dt: f64, mut fluid: impl FnMut(&Kinematics) -> BodyLoads) -> StepReport {
    body.predict(dt);
    let max = body.coupler.as_ref().map_or(1, |c| c.settings.max_iterations);
    for _ in 0..max {
        let l = fluid(&body.kinematics());
        body.correct(&l);
        if body.coupler.as_ref().is_none_or(|c| c.converged) {
            break;
        }
    }
    let (iterations, residual, converged) = body.coupling_status().unwrap_or((1, 0.0, true));
    body.commit();
    StepReport { iterations, residual, converged, state: body.committed() }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::{v3, Mat3, Vec3};
    use crate::state::loads;

    /// Model problem for added mass: the fluid pushes back with −m_a·a on the trial motion,
    /// plus a buoyancy-like constant force. The exact acceleration is F / (m + m_a) − ...
    fn added_mass_case(ratio: f64, mode: CouplingMode) -> (StepReport, f64) {
        let m = 100.0;
        let ma = ratio * m;
        let fb = 3000.0;
        let settings = CouplingSettings { mode, max_iterations: 200, tolerance: 1e-10, ..Default::default() };
        let mut b = SixDof::new(m, Mat3::diag(v3(10.0, 10.0, 10.0)), Kinematics::default()).with_coupling(settings);
        let mut rep = None;
        for _ in 0..5 {
            rep = Some(coupled_step(&mut b, 0.01, |s| loads(v3(0.0, 0.0, fb - ma * s.acc.z), Vec3::ZERO)));
        }
        let exact = (fb - m * 9.80665) / (m + ma);
        (rep.unwrap(), exact)
    }

    #[test]
    fn aitken_converges_where_explicit_diverges() {
        // added mass 3× the body mass: plain fixed-point would multiply errors by −3 each pass
        let (r, exact) = added_mass_case(3.0, CouplingMode::Implicit);
        assert!(r.converged, "{r:?}");
        assert!((r.state.acc.z - exact).abs() < 1e-6 * exact.abs(), "{} vs {exact}", r.state.acc.z);
        assert!(r.iterations < 20, "{}", r.iterations);
        let (e, exact) = added_mass_case(3.0, CouplingMode::Explicit);
        assert!((e.state.acc.z - exact).abs() > 1.0, "explicit should be far off: {}", e.state.acc.z);
    }

    #[test]
    fn auto_choice_explains_itself() {
        // lifeboat: 10 t, 18 m³ hull in sea water → implicit
        let r = choose_coupling(10_000.0, 18.0, 1025.0);
        assert_eq!(r.value, CouplingMode::Implicit);
        assert!(r.is_auto());
        if let crate::contract::Source::Auto { formula, inputs, .. } = &r.source {
            assert!(formula.contains("added mass"));
            assert_eq!(inputs.len(), 4);
        }
        // steel ball in air → explicit
        assert_eq!(choose_coupling(10.0, 0.00127, 1.2).value, CouplingMode::Explicit);
    }
}
