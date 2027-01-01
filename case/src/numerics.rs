// SPDX-License-Identifier: AGPL-3.0-or-later
//! The finite-volume solver's numerics as optional values: the order of the convection of
//! momentum and of the turbulence equations and of the time discretisation, the under-relaxation
//! of momentum, pressure, turbulence and energy, the mesh correction passes and the robust start
//! of a steady run. Each is automatic, with the rule the solver has always used, until you set
//! it, which locks it (`value.set` on the solver node), as the scheme and under-relaxation
//! settings on the solver and physics nodes of STAR-CCM+ (Segregated Flow, Segregated Energy,
//! the turbulence solver, Implicit Unsteady) and Fluent's Solution Methods and Solution
//! Controls. A case that sets none runs as before: the solver keeps its own values where you set
//! nothing.

use crate::resolved::Resolved;
use serde::{Deserialize, Serialize};

/// What the automatic numerics depend on: the run in time or steady, with a RANS turbulence
/// model, with heat or transported scalars, with a fluid that rises where it is warm or light.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RunShape {
    pub transient: bool,
    pub turbulence: bool,
    pub heat: bool,
    pub buoyant: bool,
}

/// Where a finite-volume run is computed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum RunDevice {
    Gpu,
    Cpu,
}

impl RunDevice {
    pub fn id(self) -> &'static str {
        match self {
            RunDevice::Gpu => "gpu",
            RunDevice::Cpu => "cpu",
        }
    }
}

/// The numerics you set (`None`: automatic). Kept with the solver of the case; a run takes them
/// at its start and, when they change while it goes, from its next iteration.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FvNumerics {
    /// The convection of momentum: first order (upwind: robust, diffusive) or second order.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub momentum_convection: Option<Order>,
    /// The convection of the turbulence model's equations: first or second order.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence_convection: Option<Order>,
    /// The time discretisation of a run in time: first order (implicit Euler) or second (BDF2).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub time_order: Option<Order>,
    /// Momentum under-relaxation, above 0 and at most 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub momentum_relaxation: Option<f64>,
    /// Pressure under-relaxation, above 0 and at most 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure_relaxation: Option<f64>,
    /// Under-relaxation of the turbulence model's equations, above 0 and at most 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub turbulence_relaxation: Option<f64>,
    /// Under-relaxation of the energy equation and the transported scalars (steady runs), above
    /// 0 and at most 1.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy_relaxation: Option<f64>,
    /// Extra pressure-correction passes for the non-orthogonal part of the face gradients, 0 to 5.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh_correction_passes: Option<usize>,
    /// The first iterations of a steady run that limit the convection gradient, 0 to 100 000.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_iterations: Option<usize>,
    /// The linear solver of the pressure equation stops once its residual has fallen by this factor
    /// (a relative tolerance), above 0 and at most 1: expert setting.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure_tolerance: Option<f64>,
    /// The same for the momentum equations.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub momentum_tolerance: Option<f64>,
    /// The most iterations of the pressure equation's linear solver, 1 to 100 000.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure_max_iterations: Option<usize>,
    /// The most iterations of the momentum equations' linear solver, 1 to 100 000.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub momentum_max_iterations: Option<usize>,
    /// How many CPU threads a finite-volume run uses, at least 1 ([`FvNumerics::THREADS`]). Automatic
    /// (`None`): one per performance core on CPUs with performance and efficiency cores (pinned
    /// to them; the solver is limited by memory bandwidth and is faster so), else all the cores.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub threads: Option<usize>,
    /// Where a finite-volume run is computed: `None` is automatic (the GPU when the case runs on it and has at least
    /// [`FvNumerics::GPU_MIN_CELLS`] cells, else the CPU), `Some` is yours ([`FvNumerics::set_device`], the field
    /// `device` of `value.*`; `Gpu` that cannot be kept runs on the CPU and the run says why).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub device: Option<RunDevice>,
    /// The equations the run leaves unsolved, their fields staying as they are (STAR-CCM+: Freeze
    /// Flow; Fluent: the equations switched off). Empty (the default): solve them all.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub frozen: Vec<Equation>,
}

/// An equation of the run that can be left unsolved ([`FvNumerics::frozen`]): the flow (momentum
/// and pressure), the turbulence model's equations, or the energy (the temperature and the other
/// transported scalars and species).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Equation {
    Flow,
    Turbulence,
    Energy,
}

impl Equation {
    pub const ALL: [Equation; 3] = [Equation::Flow, Equation::Turbulence, Equation::Energy];

    pub fn id(self) -> &'static str {
        match self {
            Equation::Flow => "flow",
            Equation::Turbulence => "turbulence",
            Equation::Energy => "energy",
        }
    }

    pub fn label(self) -> &'static str {
        self.part().label()
    }

    /// The solver node child that holds its Solve check box.
    pub fn part(self) -> SolverPart {
        match self {
            Equation::Flow => SolverPart::Flow,
            Equation::Turbulence => SolverPart::Turbulence,
            Equation::Energy => SolverPart::Energy,
        }
    }

    /// The equation a word names: its id or label, in any case.
    pub fn parse(text: &str) -> Option<Equation> {
        let t = text.trim().to_lowercase();
        Equation::ALL.into_iter().find(|e| e.id() == t || e.label().to_lowercase() == t)
    }

    /// The equations a run of this shape has: the flow always, the turbulence with a RANS model
    /// (or under DES), the energy with heat or transported scalars.
    pub fn of_shape(shape: RunShape) -> Vec<Equation> {
        Equation::ALL.into_iter().filter(|e| e.part().active(shape)).collect()
    }
}

/// The numerics fields `value.*` takes, in the order the Solver panel shows them: the schemes
/// (as Fluent's Solution Methods), then the under-relaxation (its Solution Controls).
pub const FIELDS: [&str; 13] = [
    "momentum_convection",
    "turbulence_convection",
    "time_order",
    "momentum_relaxation",
    "pressure_relaxation",
    "turbulence_relaxation",
    "energy_relaxation",
    "mesh_correction_passes",
    "start_iterations",
    "pressure_tolerance",
    "momentum_tolerance",
    "pressure_max_iterations",
    "momentum_max_iterations",
];

/// The fields of [`FIELDS`] that are expert settings of the linear solvers (the Solver panel's
/// Expert fold), not the numerics of the equations.
pub const LINEAR_FIELDS: [&str; 4] = ["pressure_tolerance", "momentum_tolerance", "pressure_max_iterations", "momentum_max_iterations"];

/// A child of the solver node in the tree (STAR-CCM+: the solvers under Solvers, one for each
/// equation or stepping scheme; Fluent: the groups of Solution Methods and Controls): the
/// numerics of one part of the run.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SolverPart {
    TimeStepping,
    Flow,
    Turbulence,
    Energy,
}

impl SolverPart {
    pub const ALL: [SolverPart; 4] = [SolverPart::TimeStepping, SolverPart::Flow, SolverPart::Turbulence, SolverPart::Energy];

    /// The last segment of its tree path (`solvers/solver/time_stepping`).
    pub fn id(self) -> &'static str {
        match self {
            SolverPart::TimeStepping => "time_stepping",
            SolverPart::Flow => "flow",
            SolverPart::Turbulence => "turbulence",
            SolverPart::Energy => "energy",
        }
    }

    pub fn from_id(id: &str) -> Option<SolverPart> {
        SolverPart::ALL.into_iter().find(|p| p.id() == id)
    }

    /// The name in the tree.
    pub fn label(self) -> &'static str {
        match self {
            SolverPart::TimeStepping => "Time stepping",
            SolverPart::Flow => "Flow",
            SolverPart::Turbulence => "Turbulence",
            SolverPart::Energy => "Energy",
        }
    }

    /// The glossary term that explains it.
    pub fn word(self) -> &'static str {
        match self {
            SolverPart::TimeStepping => "Time stepping",
            SolverPart::Flow => "Flow solver",
            SolverPart::Turbulence => "Turbulence solver",
            SolverPart::Energy => "Energy solver",
        }
    }

    /// The numerics values ([`FIELDS`]) it holds.
    pub fn fields(self) -> &'static [&'static str] {
        match self {
            SolverPart::TimeStepping => &["time_order", "start_iterations"],
            SolverPart::Flow => &[
                "momentum_convection",
                "momentum_relaxation",
                "pressure_relaxation",
                "mesh_correction_passes",
                "pressure_tolerance",
                "momentum_tolerance",
                "pressure_max_iterations",
                "momentum_max_iterations",
            ],
            SolverPart::Turbulence => &["turbulence_convection", "turbulence_relaxation"],
            SolverPart::Energy => &["energy_relaxation"],
        }
    }

    /// The part a numerics value belongs to.
    pub fn of(field: &str) -> Option<SolverPart> {
        SolverPart::ALL.into_iter().find(|p| p.fields().contains(&field))
    }

    /// Whether a run of this shape has the part: time stepping and flow always, the turbulence
    /// with a RANS model (or under DES), the energy with heat or transported scalars.
    pub fn active(self, shape: RunShape) -> bool {
        match self {
            SolverPart::TimeStepping | SolverPart::Flow => true,
            SolverPart::Turbulence => shape.turbulence,
            SolverPart::Energy => shape.heat,
        }
    }
}

/// The linear solvers' own settings, as they ran before they could be set: the pressure equation
/// to a residual 100 times lower in at most 1000 iterations, the momentum equations 10 times
/// lower in at most 200.
pub const PRESSURE_TOLERANCE: f64 = 0.01;
pub const MOMENTUM_TOLERANCE: f64 = 0.1;
pub const PRESSURE_MAX_ITERATIONS: usize = 1000;
pub const MOMENTUM_MAX_ITERATIONS: usize = 200;

/// The order of a discretisation: first (robust, with more numerical diffusion) or second
/// (accurate).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Order {
    First,
    Second,
}

impl Order {
    pub const ALL: [Order; 2] = [Order::First, Order::Second];

    pub fn id(self) -> &'static str {
        match self {
            Order::First => "first",
            Order::Second => "second",
        }
    }

    /// The order as a row's number: 1 or 2.
    pub fn number(self) -> f64 {
        match self {
            Order::First => 1.0,
            Order::Second => 2.0,
        }
    }

    /// The order of a row's number, 1 or 2.
    pub fn of_number(x: f64) -> Option<Order> {
        Order::ALL.into_iter().find(|o| o.number() == x)
    }

    /// The order a word names: its id, 1 or 2, "1st", or a choice's label ("First order
    /// (robust)").
    pub fn parse(text: &str) -> Option<Order> {
        let t = text.trim().to_lowercase();
        if t == "1" || t.starts_with("first") || t.starts_with("1st") {
            Some(Order::First)
        } else if t == "2" || t.starts_with("second") || t.starts_with("2nd") {
            Some(Order::Second)
        } else {
            None
        }
    }
}

/// What a numerics value is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// An under-relaxation factor.
    Factor,
    /// A whole number (passes, iterations).
    Count,
    /// An [`Order`], with its choices ([`FvNumerics::choices`]).
    Order,
}

/// One numerics value as a run of a shape takes it: yours, or the automatic one, with why.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub field: &'static str,
    pub label: &'static str,
    /// The value as a number: a relaxation factor, a count (passes, iterations) or an order
    /// (1 or 2).
    pub value: Resolved<f64>,
    /// Whether the run of this shape uses it (turbulence relaxation without a turbulence model
    /// does not); the value stays and counts once it does.
    pub used: bool,
    pub kind: Kind,
}

impl Row {
    /// The value in words: "0.6", "60", "Second order (accurate)".
    pub fn words(&self) -> String {
        let v = self.value.value;
        match self.kind {
            Kind::Factor => format!("{v}"),
            Kind::Count => format!("{}", v as u64),
            Kind::Order => FvNumerics::choices(self.field)
                .and_then(|c| c.into_iter().find(|(o, _)| o.number() == v))
                .map_or_else(|| format!("{v}"), |(_, label)| label.to_string()),
        }
    }

    /// The order of an [`Kind::Order`] row.
    pub fn order(&self) -> Option<Order> {
        (self.kind == Kind::Order).then(|| Order::of_number(self.value.value)).flatten()
    }

    /// Why the value is what it is, with the value in words.
    pub fn explain(&self) -> String {
        Resolved { value: self.words(), source: self.value.source.clone(), locked: self.value.locked }.explain(self.label)
    }
}

impl FvNumerics {
    /// The field `value.*` takes for the CPU threads of a run: it belongs to every finite-volume
    /// solver, so it is not one of [`FIELDS`] (those belong to the pressure-based solver).
    pub const THREADS: &'static str = "threads";

    /// The cores of this computer.
    pub fn cores() -> usize {
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)
    }

    /// The threads the environment asks for: `RAYON_NUM_THREADS`, when it is a whole number of
    /// at least 1 (as rayon reads it).
    pub fn env_threads() -> Option<usize> {
        std::env::var("RAYON_NUM_THREADS").ok()?.parse().ok().filter(|n| *n > 0)
    }

    /// The threads of a run whose case sets none: `RAYON_NUM_THREADS`, else all the cores less
    /// `leave_free` (a background job leaves one), at least 1.
    pub fn automatic_threads(leave_free: usize) -> usize {
        FvNumerics::env_threads().unwrap_or_else(|| FvNumerics::cores().saturating_sub(leave_free).max(1))
    }

    /// The CPU threads of a run as it takes them: yours, or automatic (`RAYON_NUM_THREADS` when
    /// it is set; else the count shown is the cores of this computer, and on a CPU with
    /// performance and efficiency cores the run uses one thread per performance core).
    pub fn threads_row(&self) -> Resolved<usize> {
        match self.threads {
            Some(n) => Resolved::user(n),
            None => {
                if let Some(n) = FvNumerics::env_threads() {
                    return Resolved::auto(n, "fv.threads", "the environment variable RAYON_NUM_THREADS", vec![crate::resolved::Input::new("RAYON_NUM_THREADS", n)]);
                }
                let cores = FvNumerics::cores();
                Resolved::auto(
                    cores,
                    "fv.threads",
                    "one per performance core on CPUs with performance and efficiency cores, else all the cores of this computer; a job in the background leaves one core free so that Studio stays responsive",
                    vec![crate::resolved::Input::new("cores of this computer", cores)],
                )
            }
        }
    }

    /// The CPU threads a run uses: yours, else [`FvNumerics::automatic_threads`].
    pub fn run_threads(&self, leave_free: usize) -> usize {
        self.threads.map_or_else(|| FvNumerics::automatic_threads(leave_free), |n| n.max(1))
    }

    /// Set (`Some`: a whole number from 1 to 1024) or hand back (`None`) the CPU threads.
    pub fn set_threads(&mut self, v: Option<f64>) -> Result<(), String> {
        self.threads = match v {
            Some(x) if !((1.0..=1024.0).contains(&x) && x.fract() == 0.0) => return Err(format!("the CPU threads are a whole number from 1 to 1024, not {x}")),
            v => v.map(|x| x as usize),
        };
        Ok(())
    }

    /// Below this many cells the automatic device is the CPU: a step is then so short that the GPU's fixed cost per
    /// step (submissions and read-backs) eats its gain, and a small case does not need it.
    pub const GPU_MIN_CELLS: usize = 50_000;

    /// Whether a run of `cells` cells and the device of this case goes to the GPU when the case can run there: yours,
    /// else automatic by [`FvNumerics::GPU_MIN_CELLS`].
    pub fn wants_gpu(&self, cells: usize) -> bool {
        match self.device {
            Some(d) => d == RunDevice::Gpu,
            None => cells >= FvNumerics::GPU_MIN_CELLS,
        }
    }

    /// The device as a row: yours, or automatic.
    pub fn device_row(&self) -> Resolved<RunDevice> {
        match self.device {
            Some(d) => Resolved::user(d),
            None => Resolved::auto(
                RunDevice::Gpu,
                "fv.device",
                format!("the GPU when the case runs on it (the run says before it starts what stays on the CPU and why) and has at least {} cells; smaller cases run on the CPU", FvNumerics::GPU_MIN_CELLS),
                vec![],
            ),
        }
    }

    /// Set (`Some`) or hand back (`None`: automatic) the device.
    pub fn set_device(&mut self, d: Option<RunDevice>) {
        self.device = d;
    }

    /// The field `value.*` takes for the equations left unsolved ([`FvNumerics::frozen`]); like
    /// the threads it belongs to every pressure-based run, not to one part of it.
    pub const FROZEN: &'static str = "frozen";

    /// Whether the run leaves `e` unsolved.
    pub fn is_frozen(&self, e: Equation) -> bool {
        self.frozen.contains(&e)
    }

    /// The frozen equations as a row: yours (in the order flow, turbulence, energy), or automatic
    /// (none: every equation is solved), with the equations as words.
    pub fn frozen_row(&self) -> Resolved<String> {
        if self.frozen.is_empty() {
            return Resolved::auto("none: every equation is solved".to_string(), "fv.frozen", "no equation is frozen unless you freeze it", vec![]);
        }
        let words: Vec<&str> = Equation::ALL.into_iter().filter(|e| self.is_frozen(*e)).map(Equation::label).collect();
        Resolved::user(words.join(", "))
    }

    /// Freeze the equations in `v` (`None` or an empty list: solve them all again). A run of
    /// `shape` must keep one equation solved, and has only the equations [`Equation::of_shape`]
    /// lists.
    pub fn set_frozen(&mut self, v: Option<Vec<Equation>>, shape: RunShape) -> Result<(), String> {
        let v = v.unwrap_or_default();
        let have = Equation::of_shape(shape);
        let names = |l: &[Equation]| l.iter().map(|e| e.label()).collect::<Vec<_>>().join(", ");
        if let Some(e) = v.iter().find(|e| !have.contains(e)) {
            let why = match e {
                Equation::Turbulence => "this run has no RANS turbulence model, so it has no turbulence equations",
                Equation::Energy => "this run has no heat or transported scalars, so it has no energy equation",
                Equation::Flow => "the flow is always solved for",
            };
            return Err(format!("cannot freeze {}: {why} (this run solves for: {})", e.label(), names(&have)));
        }
        let frozen: Vec<Equation> = Equation::ALL.into_iter().filter(|e| v.contains(e)).collect();
        if !have.is_empty() && have.iter().all(|e| frozen.contains(e)) {
            return Err(format!("freezing {} would leave nothing to solve: this run has {} and one of them has to stay solved", names(&frozen), names(&have)));
        }
        self.frozen = frozen;
        Ok(())
    }

    /// Whether nothing is set: every value automatic.
    pub fn is_auto(&self) -> bool {
        *self == FvNumerics::default()
    }

    /// The label of a field, as the Solver panel and `value.list` show it.
    pub fn label(field: &str) -> Option<&'static str> {
        Some(match field {
            "momentum_convection" => "Momentum convection",
            "turbulence_convection" => "Turbulence convection",
            "time_order" => "Time discretization",
            "momentum_relaxation" => "Momentum under-relaxation",
            "pressure_relaxation" => "Pressure under-relaxation",
            "turbulence_relaxation" => "Turbulence under-relaxation",
            "energy_relaxation" => "Energy under-relaxation",
            "mesh_correction_passes" => "Mesh correction passes",
            "start_iterations" => "Robust start iterations",
            "pressure_tolerance" => "Pressure solver tolerance",
            "momentum_tolerance" => "Momentum solver tolerance",
            "pressure_max_iterations" => "Pressure solver maximum iterations",
            "momentum_max_iterations" => "Momentum solver maximum iterations",
            _ => return None,
        })
    }

    /// The choices of an order (`None` for the other fields), with their labels.
    pub fn choices(field: &str) -> Option<[(Order, &'static str); 2]> {
        match field {
            "momentum_convection" | "turbulence_convection" => Some([(Order::First, "First order (robust)"), (Order::Second, "Second order (accurate)")]),
            "time_order" => Some([(Order::First, "First order (Euler implicit)"), (Order::Second, "Second order (BDF2)")]),
            _ => None,
        }
    }

    /// Every value as a run of `shape` takes it, in the order of [`FIELDS`].
    pub fn rows(&self, shape: RunShape) -> Vec<Row> {
        FIELDS.iter().map(|f| self.row(f, shape).expect("every field has a row")).collect()
    }

    /// One value as a run of `shape` takes it.
    pub fn row(&self, field: &str, shape: RunShape) -> Option<Row> {
        let steady = !shape.transient;
        let order = |o: Option<Order>| o.map(Order::number);
        let (field, user, auto, used, kind): (&'static str, Option<f64>, Resolved<f64>, bool, Kind) = match field {
            "momentum_convection" => (
                "momentum_convection",
                order(self.momentum_convection),
                Resolved::auto(
                    2.0,
                    "fv.convection.momentum",
                    "second order: linear upwind for laminar flow, the bounded limited-linear scheme with a RANS model, the scale-resolving model's central blend for LES and DES; first order (upwind) is robust but smears the flow, to get a difficult run going",
                    vec![],
                ),
                true,
                Kind::Order,
            ),
            "turbulence_convection" => (
                "turbulence_convection",
                order(self.turbulence_convection),
                Resolved::auto(
                    2.0,
                    "fv.convection.turbulence",
                    "second order, bounded (limited linear), so that the turbulence quantities stay positive where they change by orders of magnitude",
                    vec![],
                ),
                shape.turbulence,
                Kind::Order,
            ),
            "time_order" => (
                "time_order",
                order(self.time_order),
                Resolved::auto(
                    2.0,
                    "fv.time_order",
                    "second order (BDF2, from the two previous time levels); the first time step, and the one after the time step changes, take first order (implicit Euler), which needs only the previous one",
                    vec![],
                ),
                shape.transient,
                Kind::Order,
            ),
            "momentum_relaxation" => (
                "momentum_relaxation",
                self.momentum_relaxation,
                if shape.transient {
                    Resolved::auto(0.9, "fv.relax.momentum", "0.9 in time: each time step converges within its inner iterations", vec![])
                } else {
                    Resolved::auto(
                        0.6,
                        "fv.relax.momentum",
                        "0.6 for a steady run: one iteration a pseudo time step needs it below SIMPLEC's usual 0.8 on 3D meshes around bluff bodies; lower it if the run diverges",
                        vec![],
                    )
                },
                true,
                Kind::Factor,
            ),
            "pressure_relaxation" => (
                "pressure_relaxation",
                self.pressure_relaxation,
                Resolved::auto(1.0, "fv.relax.pressure", "1.0: SIMPLEC's velocity correction is consistent with the pressure correction, which then needs no under-relaxation (0.7 in a steady run on a mesh of tetrahedra or polyhedra: at 1.0 the iteration is at the edge of stability there, and nothing is lost at 0.7)", vec![]),
                true,
                Kind::Factor,
            ),
            "turbulence_relaxation" => (
                "turbulence_relaxation",
                self.turbulence_relaxation,
                Resolved::auto(0.7, "fv.relax.turbulence", "0.7 for the equations of the RANS models (k, ω, ε, ν̃, intermittency)", vec![]),
                shape.turbulence,
                Kind::Factor,
            ),
            "energy_relaxation" => (
                "energy_relaxation",
                self.energy_relaxation,
                if shape.buoyant {
                    Resolved::auto(
                        0.9,
                        "fv.relax.energy",
                        "0.9 where the fluid rises when it is warm or light: the flow and what drives it are solved one after the other, and would chase each other if the temperature went all the way at once",
                        vec![],
                    )
                } else {
                    Resolved::auto(1.0, "fv.relax.energy", "1.0: the energy equation and the transported scalars of a steady run are not under-relaxed", vec![])
                },
                shape.heat && steady,
                Kind::Factor,
            ),
            "mesh_correction_passes" => (
                "mesh_correction_passes",
                self.mesh_correction_passes.map(|n| n as f64),
                Resolved::auto(1.0, "fv.mesh_correction", "one extra pressure-correction pass for the non-orthogonal part of the face gradients (none on a mesh of polyhedra, more than 8 faces to a cell: there the second pass made the explicit correction unstable, in a steady run and in a run in time)", vec![]),
                true,
                Kind::Count,
            ),
            "start_iterations" => (
                "start_iterations",
                self.start_iterations.map(|n| n as f64),
                Resolved::auto(
                    60.0,
                    "fv.robust_start",
                    "a steady run without a turbulence model limits the convection gradient (towards first-order upwinding where the flow is steep) for its first 60 iterations, until the flow has settled from its start; then it runs on to the more accurate unlimited solution (a mesh of tetrahedra keeps the limiter for the whole run, in time too: without it a disturbance grew upstream after about 300 iterations). With a turbulence model the velocity's scheme (limited linear) limits itself in every iteration, and needs no such start",
                    vec![],
                ),
                steady && !shape.turbulence && self.momentum_convection != Some(Order::First),
                Kind::Count,
            ),
            "pressure_tolerance" => (
                "pressure_tolerance",
                self.pressure_tolerance,
                Resolved::auto(
                    PRESSURE_TOLERANCE,
                    "fv.linear.pressure_tolerance",
                    "0.01: each pressure solve ends once its residual has fallen by a factor of 100; the outer iterations do the rest. Lower it if the pressure residual stalls, raise it to save time",
                    vec![],
                ),
                true,
                Kind::Factor,
            ),
            "momentum_tolerance" => (
                "momentum_tolerance",
                self.momentum_tolerance,
                Resolved::auto(MOMENTUM_TOLERANCE, "fv.linear.momentum_tolerance", "0.1: each momentum solve ends once its residual has fallen by a factor of 10, which the outer iterations make up for", vec![]),
                true,
                Kind::Factor,
            ),
            "pressure_max_iterations" => (
                "pressure_max_iterations",
                self.pressure_max_iterations.map(|n| n as f64),
                Resolved::auto(PRESSURE_MAX_ITERATIONS as f64, "fv.linear.pressure_max_iterations", "1000 iterations of the pressure solve at most, whatever its tolerance", vec![]),
                true,
                Kind::Count,
            ),
            "momentum_max_iterations" => (
                "momentum_max_iterations",
                self.momentum_max_iterations.map(|n| n as f64),
                Resolved::auto(MOMENTUM_MAX_ITERATIONS as f64, "fv.linear.momentum_max_iterations", "200 iterations of a momentum solve at most, whatever its tolerance", vec![]),
                true,
                Kind::Count,
            ),
            _ => return None,
        };
        let label = FvNumerics::label(field)?;
        Some(Row { field, label, value: user.map(Resolved::user).unwrap_or(auto), used, kind })
    }

    /// The values you set, in words ("Momentum under-relaxation 0.4, Mesh correction passes
    /// 2"); `None` when every value is automatic.
    pub fn describe(&self, shape: RunShape) -> Option<String> {
        let mut set: Vec<String> = self.rows(shape).into_iter().filter(|r| r.value.locked).map(|r| format!("{} {}", r.label, r.words())).collect();
        if !self.frozen.is_empty() {
            set.push(format!("Frozen: {}", self.frozen_row().value));
        }
        (!set.is_empty()).then(|| set.join(", "))
    }

    /// Set (`Some`) or hand back (`None`) one value, checked: an order 1 or 2 ([`Order::number`]),
    /// a relaxation factor above 0 and at most 1, a whole number of passes from 0 to 5 or of
    /// iterations from 0 to 100 000.
    pub fn set(&mut self, field: &str, v: Option<f64>) -> Result<(), String> {
        let order = |v: Option<f64>| match v {
            Some(x) => Order::of_number(x).map(Some).ok_or_else(|| format!("the order is first or second (1 or 2), not {x}")),
            None => Ok(None),
        };
        let relax = |v: Option<f64>| match v {
            Some(x) if !(x > 0.0 && x <= 1.0) => Err(format!("an under-relaxation factor is above 0 and at most 1, not {x}")),
            v => Ok(v),
        };
        let tolerance = |v: Option<f64>| match v {
            Some(x) if !(x > 0.0 && x <= 1.0) => Err(format!("a linear solver tolerance is the factor its residual falls by, above 0 and at most 1, not {x}")),
            v => Ok(v),
        };
        let iterations = |v: Option<f64>, what: &str| match v {
            Some(x) if !((1.0..=100_000.0).contains(&x) && x.fract() == 0.0) => Err(format!("{what} is a whole number from 1 to 100000, not {x}")),
            v => Ok(v.map(|x| x as usize)),
        };
        let whole = |v: Option<f64>, max: f64, what: &str| match v {
            Some(x) if !(x >= 0.0 && x <= max && x.fract() == 0.0) => Err(format!("{what} is a whole number from 0 to {max}, not {x}")),
            v => Ok(v.map(|x| x as usize)),
        };
        match field {
            "momentum_convection" => self.momentum_convection = order(v)?,
            "turbulence_convection" => self.turbulence_convection = order(v)?,
            "time_order" => self.time_order = order(v)?,
            "momentum_relaxation" => self.momentum_relaxation = relax(v)?,
            "pressure_relaxation" => self.pressure_relaxation = relax(v)?,
            "turbulence_relaxation" => self.turbulence_relaxation = relax(v)?,
            "energy_relaxation" => self.energy_relaxation = relax(v)?,
            "mesh_correction_passes" => self.mesh_correction_passes = whole(v, 5.0, "the number of mesh correction passes")?,
            "start_iterations" => self.start_iterations = whole(v, 100_000.0, "the number of robust start iterations")?,
            "pressure_tolerance" => self.pressure_tolerance = tolerance(v)?,
            "momentum_tolerance" => self.momentum_tolerance = tolerance(v)?,
            "pressure_max_iterations" => self.pressure_max_iterations = iterations(v, "the most iterations of the pressure solver")?,
            "momentum_max_iterations" => self.momentum_max_iterations = iterations(v, "the most iterations of the momentum solver")?,
            _ => return Err(format!("the solver has no numerics value \"{field}\" (it has: {})", FIELDS.join(", "))),
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equations_can_be_frozen_but_not_all_of_them_and_only_those_the_run_has() {
        let laminar = RunShape::default();
        let hot = RunShape { heat: true, ..laminar };
        let full = RunShape { transient: true, turbulence: true, heat: true, buoyant: false };
        let mut n = FvNumerics::default();
        assert!(n.frozen_row().is_auto() && n.describe(hot).is_none());
        // the energy on a frozen flow
        n.set_frozen(Some(vec![Equation::Flow]), hot).unwrap();
        assert_eq!((n.is_frozen(Equation::Flow), n.is_frozen(Equation::Energy)), (true, false));
        assert_eq!((n.frozen_row().value.as_str(), n.frozen_row().locked), ("Flow", true));
        assert_eq!(serde_json::to_value(&n).unwrap(), serde_json::json!({"frozen": ["flow"]}));
        assert_eq!(n.describe(hot).as_deref(), Some("Frozen: Flow"));
        // the order of the list does not matter; nothing frozen twice
        n.set_frozen(Some(vec![Equation::Energy, Equation::Flow, Equation::Energy]), full).unwrap();
        assert_eq!(n.frozen, [Equation::Flow, Equation::Energy]);
        // every equation of the run: refused, with the reason
        let e = n.set_frozen(Some(vec![Equation::Flow, Equation::Energy, Equation::Turbulence]), full).unwrap_err();
        assert!(e.contains("nothing to solve"), "{e}");
        assert!(n.set_frozen(Some(vec![Equation::Flow]), laminar).unwrap_err().contains("nothing to solve"));
        // an equation the run does not have
        assert!(n.set_frozen(Some(vec![Equation::Turbulence]), hot).unwrap_err().contains("no RANS turbulence model"));
        assert!(n.set_frozen(Some(vec![Equation::Energy]), laminar).unwrap_err().contains("no heat"));
        assert_eq!(n.frozen, [Equation::Flow, Equation::Energy], "a refused setting changes nothing");
        // reset, and old files without the key open
        n.set_frozen(None, hot).unwrap();
        assert!(n.frozen.is_empty() && n.is_auto());
        assert_eq!(serde_json::from_str::<FvNumerics>("{}").unwrap(), FvNumerics::default());
        assert_eq!((Equation::parse("Energy"), Equation::parse(" flow "), Equation::parse("heat")), (Some(Equation::Energy), Some(Equation::Flow), None));
    }

    #[test]
    fn every_numerics_value_belongs_to_one_part_of_the_solver() {
        for f in FIELDS {
            assert_eq!(SolverPart::ALL.iter().filter(|p| p.fields().contains(&f)).count(), 1, "{f}");
            assert!(SolverPart::of(f).is_some());
        }
        let laminar = RunShape::default();
        let hot = RunShape { transient: true, turbulence: true, heat: true, buoyant: false };
        let parts = |s: RunShape| SolverPart::ALL.into_iter().filter(|p| p.active(s)).map(SolverPart::id).collect::<Vec<_>>();
        assert_eq!(parts(laminar), ["time_stepping", "flow"]);
        assert_eq!(parts(hot), ["time_stepping", "flow", "turbulence", "energy"]);
        assert_eq!(SolverPart::from_id("flow"), Some(SolverPart::Flow));
        assert_eq!(SolverPart::from_id("mesh"), None);
    }

    #[test]
    fn automatic_numerics_are_the_solvers_own_and_yours_lock() {
        let steady = RunShape { turbulence: true, ..RunShape::default() };
        let mut n = FvNumerics::default();
        assert!(n.is_auto());
        let rows = n.rows(steady);
        assert_eq!(rows.iter().map(|r| r.value.value).collect::<Vec<_>>(), vec![2.0, 2.0, 2.0, 0.6, 1.0, 0.7, 1.0, 1.0, 60.0, 0.01, 0.1, 1000.0, 200.0]);
        assert_eq!(rows[0].words(), "Second order (accurate)");
        assert_eq!(rows[2].words(), "Second order (BDF2)");
        // the time discretisation counts in time only, the turbulence convection with a model
        assert!(!n.row("time_order", steady).unwrap().used && n.row("time_order", RunShape { transient: true, ..steady }).unwrap().used);
        assert!(!n.row("turbulence_convection", RunShape { turbulence: false, ..steady }).unwrap().used);
        assert!(rows.iter().all(|r| r.value.is_auto()));
        assert_eq!(n.row("momentum_relaxation", RunShape { transient: true, ..steady }).unwrap().value.value, 0.9);
        // a steady run's energy relaxation is used with heat only; the robust start is steady only
        assert!(!n.row("energy_relaxation", steady).unwrap().used);
        // what rises where it is warm does not take the temperature all the way at once
        let warm = RunShape { heat: true, buoyant: true, ..steady };
        assert_eq!(n.row("energy_relaxation", warm).map(|r| (r.value.value, r.used)), Some((0.9, true)));
        // and it limits linear upwind's slopes: the scheme of a run with a turbulence model holds its own back, and upwind has none
        let laminar = RunShape::default();
        assert!(n.row("start_iterations", laminar).unwrap().used && !n.row("start_iterations", steady).unwrap().used);
        assert!(!n.row("start_iterations", RunShape { transient: true, ..laminar }).unwrap().used);
        let first = FvNumerics { momentum_convection: Some(Order::First), ..FvNumerics::default() };
        assert!(!first.row("start_iterations", laminar).unwrap().used);
        n.set("momentum_relaxation", Some(0.4)).unwrap();
        n.set("mesh_correction_passes", Some(2.0)).unwrap();
        let r = n.row("momentum_relaxation", steady).unwrap();
        assert_eq!((r.value.value, r.value.locked), (0.4, true));
        assert_eq!(n.mesh_correction_passes, Some(2));
        assert!(n.set("momentum_relaxation", Some(1.5)).is_err());
        assert!(n.set("momentum_relaxation", Some(0.0)).is_err());
        assert!(n.set("mesh_correction_passes", Some(1.5)).is_err());
        assert!(n.set("mesh_correction_passes", Some(6.0)).is_err());
        assert!(n.set("nonsense", Some(1.0)).is_err());
        // an order is first or second
        n.set("momentum_convection", Some(1.0)).unwrap();
        assert_eq!(n.momentum_convection, Some(Order::First));
        let r = n.row("momentum_convection", steady).unwrap();
        assert_eq!((r.order(), r.words().as_str(), r.value.locked), (Some(Order::First), "First order (robust)", true));
        assert!(r.explain().contains("First order (robust) was set by you"), "{}", r.explain());
        assert!(n.set("time_order", Some(3.0)).is_err());
        assert_eq!((Order::parse("Second order (BDF2)"), Order::parse("1st"), Order::parse("third")), (Some(Order::Second), Some(Order::First), None));
        assert_eq!(n.describe(steady).as_deref(), Some("Momentum convection First order (robust), Momentum under-relaxation 0.4, Mesh correction passes 2"));
        n.set("momentum_convection", None).unwrap();
        n.set("momentum_relaxation", None).unwrap();
        n.set("mesh_correction_passes", None).unwrap();
        assert!(n.is_auto());
        assert_eq!(n.describe(steady), None);
        // only what is set is written
        n.set("start_iterations", Some(200.0)).unwrap();
        assert_eq!(n.describe(steady).as_deref(), Some("Robust start iterations 200"));
        assert_eq!(serde_json::to_value(&n).unwrap(), serde_json::json!({"start_iterations": 200}));
        // the linear solvers: a tolerance is a factor, the iterations a whole number from 1
        n.set("pressure_tolerance", Some(0.001)).unwrap();
        n.set("momentum_max_iterations", Some(50.0)).unwrap();
        assert_eq!((n.pressure_tolerance, n.momentum_max_iterations), (Some(0.001), Some(50)));
        assert!(n.set("pressure_tolerance", Some(0.0)).is_err() && n.set("momentum_tolerance", Some(2.0)).is_err());
        assert!(n.set("pressure_max_iterations", Some(0.0)).is_err() && n.set("pressure_max_iterations", Some(1.5)).is_err());
        let r = n.row("pressure_tolerance", steady).unwrap();
        assert_eq!((r.value.value, r.value.locked), (0.001, true));
        assert!(n.row("momentum_tolerance", steady).unwrap().value.is_auto());
        // the threads: a whole number from 1, automatic all the cores
        let mut t = FvNumerics::default();
        assert!(t.threads_row().is_auto() && t.threads_row().value >= 1);
        match FvNumerics::env_threads() {
            // RAYON_NUM_THREADS, where it is set, is the number, whatever a job would leave free
            Some(n) => assert_eq!((t.run_threads(0), t.run_threads(1_000)), (n, n)),
            None => {
                assert_eq!(t.run_threads(0), FvNumerics::cores());
                assert_eq!(t.run_threads(1_000), 1, "a job leaves cores free but never all");
            }
        }
        t.set_threads(Some(3.0)).unwrap();
        assert_eq!((t.run_threads(1), t.threads_row().locked), (3, true));
        assert!(t.set_threads(Some(0.0)).is_err() && t.set_threads(Some(2.5)).is_err());
        t.set_threads(None).unwrap();
        assert!(t.is_auto());
    }
}
