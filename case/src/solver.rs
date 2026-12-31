// SPDX-License-Identifier: AGPL-3.0-or-later
//! The one interface every flow solver (LBM, FV) offers the run engine. It is built around
//! outer iterations so a body can be coupled implicitly: each time step is
//! `begin_step(dt)`, then `outer_iter(bodies)` until converged while the motion model corrects
//! the body states with [`Solver::body_loads`], then `end_step()`. A steady solver treats one
//! pseudo-time step the same way; an explicit solver (LBM) converges in one outer iteration.
//!
//! Solvers are built by their own constructors from the case and its meshes; the run engine then
//! drives them only through this trait. [`step_coupled`] is the reference driver.

use crate::checkpoint::Checkpointable;
use crate::field::FieldSource;
use crate::issue::NodePath;
use crate::motion::{MotionModel, RigidBodyState};
use crate::units::{shown, shown_in};
use serde::{Deserialize, Serialize};
use std::fmt;

/// Residual of one equation after an outer iteration (normalised, so 1e-4 means "4 orders down").
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Residual {
    pub field: String,
    pub value: f64,
}

#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct OuterInfo {
    pub residuals: Vec<Residual>,
    /// The solver's own convergence test for this time step passed.
    pub converged: bool,
}

#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StepInfo {
    /// Time at the end of the step.
    pub time: f64,
    /// Largest flow Courant number.
    pub cfl_flow: Option<f64>,
    /// Largest Courant number at the free surface (VOF), checked in the preflight and the report.
    pub cfl_iface: Option<f64>,
    pub residuals: Vec<Residual>,
    pub outer_iters: usize,
}

/// Where the Courant number of a run in time is largest now, and how much of the flow is
/// above 1: the advisor's "near (x, y, z)" and its share of cells.
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct CourantSpot {
    /// The largest flow Courant number and the cell centre it is in.
    pub flow: f64,
    pub flow_at: Option<[f64; 3]>,
    /// Share of the cells (0-1) with a flow Courant number above 1.
    pub above_one: f64,
    /// A free surface: the largest Courant number among the cells at the surface and where.
    pub interface: Option<f64>,
    pub interface_at: Option<[f64; 3]>,
    /// The same of the cells that limit a time step, where the solver tells them from the thin ones along
    /// walls ([`Solver::limiting_courant`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub limiting: Option<LimitingCourant>,
}

/// The Courant numbers of the cells that limit a time step: those away from walls. The thin cells along a wall have
/// high ones in every run with wall layers, and the flow goes along them.
#[derive(Clone, Copy, Debug, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct LimitingCourant {
    pub largest: f64,
    pub mean: f64,
    /// The centre of the cell with the largest one.
    pub at: Option<[f64; 3]>,
    /// Share of these cells (0-1) above 1.
    pub above_one: f64,
}

/// Where a steady flow holds the most energy, when that is more than it can hold, or when the flow as a
/// whole leaves with more than it came in with: its solution is wrong, whatever its residuals and its
/// reports say ([`Solver::energy_spot`]).
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct EnergySpot {
    /// The cell centre where it holds the most, m, and its speed there, m/s.
    pub at: [f64; 3],
    pub speed: f64,
    /// How far that is above all that comes in, over the energy that drives the flow.
    pub times: f64,
    /// How many cells hold more than they can: none where it only leaves with too much.
    pub cells: usize,
    /// How much more the flow leaves with than it came in with, as a share of the energy that drives
    /// it, when it does.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gained: Option<f64>,
}

impl CourantSpot {
    /// The spot from each cell's flow Courant number `co`, the cell centres, and (free surface)
    /// which cells are at the interface. None when no cell has a finite number.
    pub fn of(co: &[f64], centres: &[[f64; 3]], at_interface: Option<&[bool]>) -> Option<CourantSpot> {
        let best = |keep: &dyn Fn(usize) -> bool| co.iter().enumerate().filter(|(c, v)| v.is_finite() && keep(*c)).max_by(|a, b| a.1.total_cmp(b.1)).map(|(c, v)| (*v, centres.get(c).copied()));
        let (flow, flow_at) = best(&|_| true)?;
        let n = co.iter().filter(|v| v.is_finite()).count().max(1);
        let above = co.iter().filter(|v| v.is_finite() && **v > 1.0).count();
        let iface = at_interface.and_then(|m| best(&|c| m.get(c).copied().unwrap_or(false)));
        Some(CourantSpot { flow, flow_at, above_one: above as f64 / n as f64, interface: iface.map(|i| i.0), interface_at: iface.and_then(|i| i.1), limiting: None })
    }
}

/// Force and moment (about the body's CG) on one body, in the global frame. Solvers return one
/// per body, in the order of the body states they were given.
#[derive(Clone, Copy, Debug, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct BodyLoads {
    pub force: [f64; 3],
    pub moment: [f64; 3],
}

/// What a report measures. Reports are named objects in the case; the run engine hands the
/// solver their specs and stores the [`Sample`]s it returns.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ReportQuantity {
    /// Pressure + shear force on a body's walls (all walls when `body` is None) along `direction`.
    Force { body: Option<String>, direction: [f64; 3] },
    /// Moment about `origin` around `axis`.
    Moment { body: Option<String>, axis: [f64; 3], origin: [f64; 3] },
    /// A field's value at a point (a probe). Vector fields give the component `component`.
    FieldAt { field: String, point: [f64; 3], component: usize },
    /// Area-weighted average over a boundary or a body's named surface.
    SurfaceAverage { field: String, surface: String, component: usize },
    /// Volume-weighted average over a zone (whole domain when None).
    VolumeAverage { field: String, zone: Option<String>, component: usize },
    /// Integral over a zone, e.g. the water volume for the VOF mass check.
    VolumeIntegral { field: String, zone: Option<String>, component: usize },
    /// Height of the free surface over a horizontal position ("Wave probe", "Wave gauge"), m
    /// along the up direction; the height of `point` itself does not matter.
    SurfaceHeight { point: [f64; 3] },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ReportSpec {
    /// The report's name in the case.
    pub id: String,
    pub quantity: ReportQuantity,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Sample {
    pub id: String,
    pub t: f64,
    pub value: f64,
    /// SI unit, e.g. "N".
    pub unit: String,
}

/// A solver failure, located as precisely as the solver can, so the GUI can show it in 3D
/// and suggest a fix in plain words.
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolverError {
    pub message: String,
    /// The case node most likely at fault (a boundary, the mesh, the time step).
    pub node: Option<NodePath>,
    /// (zone, cell) where it went wrong, e.g. the first cell with a NaN.
    pub cell: Option<(usize, usize)>,
    /// Where that is, in metres.
    pub position: Option<[f64; 3]>,
    /// Suggested fix, in plain words.
    pub hint: Option<String>,
    /// A one-click fix as a command on a setting that exists (a lower under-relaxation, a shorter
    /// time step), as a case issue's: the command, then run again. Studio shows it as a button in
    /// the error and `run.status` gives it to an agent.
    pub fix: Option<crate::issue::Fix>,
}

/// `v` rounded to two significant digits, for the values a fix proposes.
pub fn two_digits(v: f64) -> f64 {
    if v == 0.0 || !v.is_finite() {
        return v;
    }
    let p = 10f64.powi(v.abs().log10().floor() as i32 - 1);
    (v / p).round() * p
}

impl SolverError {
    /// With a one-click fix: `command` with `params` (a `value.set` on a setting of the case, as
    /// the issues' fixes are), labelled `label`.
    pub fn with_fix(mut self, label: impl Into<String>, command: &str, params: serde_json::Value) -> SolverError {
        self.fix = Some(crate::issue::Fix { label: label.into(), command: command.into(), params });
        self
    }

    pub fn new(message: impl Into<String>) -> SolverError {
        SolverError { message: message.into(), ..Default::default() }
    }
}

impl fmt::Display for SolverError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)?;
        if let Some(p) = self.position {
            let [x, y, z] = p.map(|v| shown(v, "m").0);
            write!(f, " (at x = {x:.3}, y = {y:.3}, z = {z:.3} {})", shown_in("m"))?;
        }
        if let Some(h) = &self.hint {
            write!(f, ". {h}")?;
        }
        Ok(())
    }
}

impl std::error::Error for SolverError {}

pub trait Solver: Checkpointable {
    /// Plain name, e.g. "Lattice Boltzmann (cumulant)".
    fn name(&self) -> String;
    /// Current simulation time in seconds.
    fn time(&self) -> f64;
    /// What loading a checkpoint did that the user should hear (a turbulence model changed since the file was written);
    /// taken, so asked for once after the load.
    fn take_load_notes(&mut self) -> Vec<String> {
        Vec::new()
    }
    /// Largest stable time step, if the solver has one (LBM's is fixed by the lattice).
    fn max_dt(&self) -> Option<f64> {
        None
    }
    /// The largest and the mean flow Courant number of the cells (outflow over volume) for a
    /// time step of `dt` on the current flow, when the solver tells them: what the run status and
    /// the reports show.
    fn courant(&self, _dt: f64) -> Option<(f64, f64)> {
        None
    }
    /// The Courant numbers of the cells that limit a time step, which adaptive time steps follow, when the
    /// solver tells them from the thin cells along walls (else all cells limit it).
    fn limiting_courant(&self, _dt: f64) -> Option<LimitingCourant> {
        None
    }
    /// Where the Courant number of the current flow is largest for a time step of `dt` (runs in
    /// time with a solver that can tell).
    fn courant_spot(&self, _dt: f64) -> Option<CourantSpot> {
        None
    }
    /// Where the current flow holds more energy than it can, when it does (steady runs with a solver
    /// that can tell): the solution is wrong there.
    fn energy_spot(&self) -> Option<EnergySpot> {
        None
    }
    /// The residuals below which the outer (inner) iterations of a time step end, for solvers
    /// that iterate their time steps until the residuals are that low (0: never, every time step
    /// takes the most iterations it may). Others ignore it.
    fn set_inner_tolerance(&mut self, _tol: f64) {}
    /// The numerics you set ([`crate::numerics::FvNumerics`]; `None` fields: the solver's own),
    /// from the next iteration on: at the start of a run and when they change while it goes.
    /// Solvers without these numerics ignore them.
    fn set_numerics(&mut self, _numerics: &crate::numerics::FvNumerics) {}
    fn begin_step(&mut self, dt: f64) -> Result<(), SolverError>;
    /// One outer (coupling) iteration with the bodies at `bodies`.
    fn outer_iter(&mut self, bodies: &[RigidBodyState]) -> Result<OuterInfo, SolverError>;
    fn end_step(&mut self) -> Result<StepInfo, SolverError>;
    fn fields(&self) -> &dyn FieldSource;
    fn sample(&self, reports: &[ReportSpec]) -> Vec<Sample>;
    /// Loads on each body from the latest outer iteration.
    fn body_loads(&self) -> Vec<BodyLoads>;
    /// The wall faces of the boundary patches named `patches` (part surfaces,
    /// "<part>/<surface>"), for hull pressure panels. The same faces in the same order every
    /// time step while the mesh keeps its faces. Solvers without wall pressures give none.
    fn wall_faces(&self, _patches: &[String]) -> Vec<WallFace> {
        Vec::new()
    }
    /// The force and moment on each wall patch from the latest iteration, for reports on
    /// named surfaces ("<part>/<surface>"). Solvers that do not resolve the part's surfaces
    /// give none.
    fn surface_loads(&self) -> Vec<SurfaceLoad> {
        Vec::new()
    }
    /// Things in the set-up that are likely wrong but do not stop the run (a wall at rest inside
    /// a rotating zone), in plain words, for the run's summary. None by default.
    fn warnings(&self) -> Vec<String> {
        Vec::new()
    }
    /// Figures for the output window when the run ends, one line each, in SI units: what the
    /// solver's physics zones report (a porous zone's pressure drop, a net's drag and lift) and
    /// the torque, shaft power and moment coefficient of rotating walls. None by default.
    fn report_lines(&self) -> Vec<String> {
        Vec::new()
    }
    /// Where the solver computes, in plain words ("GPU: …", or "CPU (GPU not used: why)"), when it is not the plain CPU
    /// run the output window says by default. None by default.
    fn device_label(&self) -> Option<String> {
        None
    }
    /// A change of device in the middle of a run (the GPU failed and the run went on the CPU), once. None by default.
    fn take_device_note(&mut self) -> Option<String> {
        None
    }
}

/// The load on one wall patch, as [`Solver::surface_loads`] gives it, in the global frame.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct SurfaceLoad {
    /// The patch: a part surface, "<part>/<surface>", or a wall of an imported mesh.
    pub surface: String,
    /// Pressure and shear force on it [N].
    pub force: [f64; 3],
    /// Its moment about the origin [N m].
    pub moment: [f64; 3],
    /// The share of `force` that is pressure [N]; the shear force is `force` less this. Zero
    /// from solvers that do not split the force.
    pub pressure_force: [f64; 3],
    /// The moment of `pressure_force` about the origin [N m].
    pub pressure_moment: [f64; 3],
    /// Whether the solver split the force (`pressure_force` is meaningful).
    pub split: bool,
}

/// One wall face as [`Solver::wall_faces`] gives it, in the global frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WallFace {
    /// Face centre [m].
    pub center: [f64; 3],
    /// Face area [m²].
    pub area: f64,
    /// Total (static) pressure on the face [Pa], as the body forces take it.
    pub pressure: f64,
    /// Water fraction of the cell beside the face, 0 to 1 (1 without a free surface).
    pub water: f64,
}

/// One time step with implicit fluid–body coupling: up to `max_outer` outer iterations, ending
/// early when the solver has converged and no body moved more than `tol` (metres, or radians
/// as quaternion change) since the last iteration.
pub fn step_coupled(solver: &mut dyn Solver, bodies: &mut [&mut dyn MotionModel], dt: f64, max_outer: usize, tol: f64) -> Result<StepInfo, SolverError> {
    solver.begin_step(dt)?;
    let mut states: Vec<RigidBodyState> = bodies.iter_mut().map(|b| b.predict(dt)).collect();
    let mut n = 0;
    for _ in 0..max_outer.max(1) {
        n += 1;
        let info = solver.outer_iter(&states)?;
        let loads = solver.body_loads();
        let mut moved: f64 = 0.0;
        for (k, b) in bodies.iter_mut().enumerate() {
            let s = b.correct(loads.get(k).ok_or_else(|| SolverError::new(format!("the solver returned no loads for body {k}")))?);
            let dp = (0..3).map(|i| (s.pos[i] - states[k].pos[i]).abs()).fold(0.0, f64::max);
            let dq = (0..4).map(|i| (s.quat[i] - states[k].quat[i]).abs()).fold(0.0, f64::max);
            moved = moved.max(dp).max(dq);
            states[k] = s;
        }
        if info.converged && moved <= tol {
            break;
        }
    }
    for b in bodies.iter_mut() {
        b.commit();
    }
    let mut s = solver.end_step()?;
    s.outer_iters = n;
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::checkpoint::{CheckpointError, Reader, Writer};
    use crate::field::{field_range, CellType, FieldInfo, MeshView, ZoneInfo};
    use crate::motion::Transform;
    use std::borrow::Cow;

    #[test]
    fn a_solver_error_can_carry_a_one_click_fix() {
        let e = SolverError::new("the flow diverged").with_fix("Halve the time step", "value.set", serde_json::json!({"field": "time_step", "value": 0.0005}));
        let f = e.fix.as_ref().unwrap();
        assert_eq!((f.command.as_str(), f.label.as_str()), ("value.set", "Halve the time step"));
        assert!(SolverError::new("x").fix.is_none());
        assert_eq!(two_digits(0.123456), 0.12);
        assert!((two_digits(0.00123456) - 0.0012).abs() < 1e-12);
        assert_eq!(two_digits(0.0), 0.0);
    }

    /// A "fluid" whose drag on the body is −c·v and which converges after three outer iterations.
    struct Damper {
        t: f64,
        dt: f64,
        iters: usize,
        v: f64,
        cells: Vec<f64>,
    }

    impl Checkpointable for Damper {
        fn save(&self, w: &mut Writer) {
            w.f64("t", self.t);
        }
        fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
            self.t = r.f64("t")?;
            Ok(())
        }
    }

    impl FieldSource for Damper {
        fn zones(&self) -> Vec<ZoneInfo> {
            vec![ZoneInfo { name: "Fluid".into(), cells: 3 }]
        }
        fn names(&self, _: usize) -> Vec<FieldInfo> {
            vec![FieldInfo { name: "Velocity".into(), unit: "m/s".into(), components: 3 }]
        }
        fn cell_values(&self, _: usize, name: &str) -> Option<Cow<'_, [f64]>> {
            (name == "Velocity").then(|| Cow::Borrowed(&self.cells[..]))
        }
        fn cell_mask(&self, _: usize) -> Cow<'_, [CellType]> {
            Cow::Owned(vec![CellType::Active, CellType::Hole, CellType::Fringe])
        }
        fn mesh_view(&self, _: usize) -> MeshView<'_> {
            MeshView::Lattice { dims: [3, 1, 1], origin: [0.0; 3], spacing: 1.0, transform: Transform::default() }
        }
    }

    impl Solver for Damper {
        fn name(&self) -> String {
            "damper".into()
        }
        fn time(&self) -> f64 {
            self.t
        }
        fn begin_step(&mut self, dt: f64) -> Result<(), SolverError> {
            self.dt = dt;
            self.iters = 0;
            Ok(())
        }
        fn outer_iter(&mut self, b: &[RigidBodyState]) -> Result<OuterInfo, SolverError> {
            self.iters += 1;
            self.v = b[0].vel[2];
            Ok(OuterInfo { residuals: vec![Residual { field: "p".into(), value: 10f64.powi(-(self.iters as i32)) }], converged: self.iters >= 3 })
        }
        fn end_step(&mut self) -> Result<StepInfo, SolverError> {
            self.t += self.dt;
            Ok(StepInfo { time: self.t, ..Default::default() })
        }
        fn fields(&self) -> &dyn FieldSource {
            self
        }
        fn sample(&self, r: &[ReportSpec]) -> Vec<Sample> {
            r.iter().map(|s| Sample { id: s.id.clone(), t: self.t, value: -2.0 * self.v, unit: "N".into() }).collect()
        }
        fn body_loads(&self) -> Vec<BodyLoads> {
            vec![BodyLoads { force: [0.0, 0.0, -2.0 * self.v], moment: [0.0; 3] }]
        }
    }

    /// Unit mass falling under gravity, implicit (backward Euler) in the fluid force.
    struct Ball {
        committed: RigidBodyState,
        trial: RigidBodyState,
        dt: f64,
        commits: usize,
    }

    impl Checkpointable for Ball {
        fn save(&self, w: &mut Writer) {
            self.committed.save(w)
        }
        fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
            self.committed.load(r)
        }
    }

    impl MotionModel for Ball {
        fn predict(&mut self, dt: f64) -> RigidBodyState {
            self.dt = dt;
            self.trial = self.committed;
            self.trial
        }
        fn correct(&mut self, l: &BodyLoads) -> RigidBodyState {
            let a = -9.81 + l.force[2];
            self.trial.vel[2] = self.committed.vel[2] + self.dt * a;
            self.trial.pos[2] = self.committed.pos[2] + self.dt * self.trial.vel[2];
            self.trial.acc[2] = a;
            self.trial
        }
        fn commit(&mut self) {
            self.committed = self.trial;
            self.commits += 1;
        }
        fn rollback(&mut self) {
            self.trial = self.committed;
        }
        fn state(&self) -> RigidBodyState {
            self.trial
        }
    }

    #[test]
    fn coupled_step_iterates_to_convergence() {
        let mut s = Damper { t: 0.0, dt: 0.0, iters: 0, v: 0.0, cells: vec![3.0, 0.0, 4.0, 1e9, 0.0, 0.0, 0.0, 0.0, 1.0] };
        let mut b = Ball { committed: RigidBodyState::default(), trial: RigidBodyState::default(), dt: 0.0, commits: 0 };
        let info = step_coupled(&mut s, &mut [&mut b], 0.1, 50, 1e-12).unwrap();
        assert_eq!(b.commits, 1);
        assert!(info.outer_iters > 3, "keeps iterating until the body stops moving");
        // fixed point of v = -0.981 + 0.1·(−2 v)  →  v = −0.981 / 1.2
        assert!((b.committed.vel[2] + 0.981 / 1.2).abs() < 1e-9, "{}", b.committed.vel[2]);
        assert!((s.time() - 0.1).abs() < 1e-15);
        let smp = s.sample(&[ReportSpec { id: "Drag".into(), quantity: ReportQuantity::Force { body: None, direction: [0.0, 0.0, 1.0] } }]);
        assert_eq!(smp[0].id, "Drag");
        // the hole cell (1e9) is ignored by colour ranges
        assert_eq!(field_range(s.fields(), 0, "Velocity"), Some((1.0, 5.0)));
        assert_eq!(s.fields().mesh_view(0).cells(), 3);
        // a single outer iteration is allowed (explicit solvers)
        let info = step_coupled(&mut s, &mut [&mut b], 0.1, 1, 0.0).unwrap();
        assert_eq!(info.outer_iters, 1);
        let e = SolverError { position: Some([1.0, 2.0, 3.0]), hint: Some("reduce the time step".into()), ..SolverError::new("pressure diverged") };
        assert_eq!(e.to_string(), "pressure diverged (at x = 1.000, y = 2.000, z = 3.000 m). reduce the time step");
    }
}
