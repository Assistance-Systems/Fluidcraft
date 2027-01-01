// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a finite-volume run will cost, before it starts: its cells, memory and device, how long an
//! iteration takes and the longest the run can last. The cells of a lattice follow from the case
//! alone ([`fluidcraft::preflight::estimate`]); these come from the mesh, so [`estimate`] takes
//! where the mesh stands ([`crate::mesh::status`]).
//!
//! The speeds are rough figures until a run on this computer has measured its own ([`record`]).
//! Studio keeps those for its next sessions ([`speeds`], [`use_speeds`]).

use crate::mesh::MeshStatus;
use fluidcraft::case::{applicable, limits_run, Basis, Case, CaseIssue, Logic, NodePath, ObjectList, RunKind, SolverMethod, StopCriterion, StopKind, STEADY_ITERATION_CAP};
use fluidcraft::preflight::{duration, gpu_info, level_of, set_level, GpuInfo, Level};
use fluidcraft_case::free_surface_turbulence::damping_applies;
use fluidcraft_case::numerics::{FvNumerics, RunDevice};
use fluidcraft_case::outlet::Backflow;
use fluidcraft_case::periodic::{PeriodicPair, PeriodicTransform};
use fluidcraft_case::rotation::WallMotion;
use fluidcraft_case::setup::{BoundaryKind, Continuum, DesBase, Phases, SubgridModel, Time, Turbulence};
use fluidcraft_mesh::memory::{self, Fit, Left};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

/// What a finite-volume run of a case will cost.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct FvEstimate {
    /// The case's fidelity; none when the mesh has a size of your own, or cells that are given.
    pub level: Option<Level>,
    pub cells: usize,
    /// The count is the mesh's own (it is made, or its cells are given); else about, from its
    /// sizes.
    pub cells_exact: bool,
    /// What the run holds in memory, about, bytes.
    pub memory: u64,
    /// What it can do with at the least, bytes: a run that does not get that is refused.
    #[serde(skip)]
    pub least_memory: u64,
    /// The device the run will use: "GPU: …" or "CPU: 8 threads".
    pub device: String,
    pub on_gpu: bool,
    /// Why the run stays on the CPU although its size, or you, ask for the graphics card.
    pub not_on_gpu: Option<String>,
    /// You asked for the graphics card, so staying on the CPU is not what you expect.
    pub gpu_asked: bool,
    /// The run goes through time: its steps are time steps, not iterations.
    pub in_time: bool,
    /// Wall-clock seconds of one iteration (or time step); none for a run in time until one has
    /// been measured here.
    pub seconds_per_step: Option<f64>,
    /// An earlier run on this computer measured the speed; else it is a rough figure.
    pub measured: bool,
    /// The most iterations (or time steps) the stopping criteria allow, when that is known.
    pub steps: Option<usize>,
    /// How long those take, s, without making the mesh.
    pub seconds: Option<f64>,
    /// How long it takes, s, when what the stopping criteria watch has settled the first time they
    /// look; none when nothing tells how early the run can end.
    pub seconds_at_least: Option<f64>,
    /// What stops the run before that, one criterion each ("\"Drag coefficient\" stays within 1 %
    /// over 100 iterations").
    pub sooner: Vec<String>,
    /// A run of the case that had settled on about as many cells, solved in the same way: this one likely takes as many
    /// iterations. None before there is one, and for a run in time.
    pub like: Option<LikeRun>,
}

/// An earlier run of a case that the next one is likely as long as.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct LikeRun {
    pub run: u32,
    /// The iterations it had settled after.
    pub steps: usize,
    /// How long as many take now, s.
    pub seconds: f64,
}

impl FvEstimate {
    /// The estimate with what `run` of the case tells, which had settled after `steps` iterations
    /// ([`Session::settled_like`](crate::Session::settled_like)).
    pub(crate) fn with_like(self, like: Option<(u32, usize)>) -> FvEstimate {
        let like = like.zip(self.seconds_per_step).map(|((run, steps), s)| LikeRun { run, steps, seconds: steps as f64 * s });
        FvEstimate { like: like.filter(|l| !self.in_time && self.seconds.is_some_and(|most| l.seconds <= most)), ..self }
    }

    /// "2 to 8 min on the CPU" for a run that stops when its answer has settled, "about 3 min on the CPU, like run 1" once
    /// the case has a run that did, "up to 8 min" when nothing tells how early that can be, "about 8 min" for one that lasts
    /// as long as its limit says. None when the time is not known.
    pub fn time_text(&self) -> Option<String> {
        let most = self.seconds?;
        let device = if self.on_gpu { "GPU" } else { "CPU" };
        if let Some(l) = &self.like {
            return Some(format!("about {} on the {device}, like run {}", duration(l.seconds), l.run));
        }
        let time = match self.seconds_at_least {
            Some(least) => between(least, most),
            None => format!("{} {}", if self.sooner.is_empty() { "about" } else { "up to" }, duration(most)),
        };
        Some(format!("{time} on the {device}"))
    }

    /// The cells in words: "41.8 k cells", or "about 54 k cells" from the mesh's sizes.
    pub fn cells_text(&self) -> String {
        format!("{} cells", self.cells_number())
    }

    /// [`FvEstimate::cells_text`] without the word.
    pub fn cells_number(&self) -> String {
        if self.cells_exact {
            crate::meshcheck::count(self.cells)
        } else {
            format!("about {}", rough(self.cells))
        }
    }

    /// Where the time comes from, in a few lines: what an iteration takes and how well that is
    /// known, how many there can be, what stops the run sooner and what comes before it.
    pub fn details(&self) -> String {
        let step = if self.in_time { "time step" } else { "iteration" };
        let mut out = vec![format!("{}, about {:.1} GB of memory.", self.cells_text(), self.memory as f64 / 1e9)];
        match self.seconds_per_step {
            Some(s) => out.push(format!(
                "About {} a {step}, {}.",
                if s < 10.0 { format!("{:.*} s", if s < 0.1 { 3 } else { 2 }, s) } else { duration(s) },
                if self.measured { "measured on this computer" } else { "a rough figure until the first run here measures it" }
            )),
            None => out.push(format!("How long a {step} takes is known once a run in time has gone here.")),
        }
        let time = |s: Option<f64>| s.map(|s| format!(" ({})", duration(s))).unwrap_or_default();
        if let Some(n) = self.steps {
            out.push(format!("At most {} {step}s{}.", crate::meshcheck::count(n), time(self.seconds)));
        }
        if !self.sooner.is_empty() {
            let from = self.seconds_at_least.zip(self.seconds_per_step).map(|(t, s)| format!(", at the earliest after {:.0} {step}s{}", t / s, time(Some(t)))).unwrap_or_default();
            out.push(format!("It stops sooner when {}{from}.", self.sooner.join(", or when ")));
        }
        if let Some(l) = &self.like {
            out.push(format!("Run {} had settled after {} {step}s{}.", l.run, crate::meshcheck::count(l.steps), time(Some(l.seconds))));
        }
        if let Some(why) = &self.not_on_gpu {
            out.push(format!("On the CPU: {why}."));
        }
        out.join("\n")
    }

    /// The device is not the one you asked for: one sentence for a user.
    pub fn problem(&self) -> Option<String> {
        let why = self.not_on_gpu.as_ref().filter(|_| self.gpu_asked)?;
        Some(format!("The graphics card is not used, so it runs on the CPU: {why}."))
    }
}

/// A time between two: "2 to 16 min", "25 s to 2 min", and "about 2 min" when they read the same.
fn between(least: f64, most: f64) -> String {
    let (a, b) = (duration(least), duration(most));
    match (a.split_once(' '), b.split_once(' ')) {
        _ if a == b => format!("about {b}"),
        (Some((n, unit)), Some((_, u))) if unit == u => format!("{n} to {b}"),
        _ => format!("{a} to {b}"),
    }
}

/// An estimated count to two digits: 54 453 is "54 k", 1 240 512 is "1.2 M".
fn rough(n: usize) -> String {
    let e = 10usize.pow((n.max(1).ilog10()).saturating_sub(1));
    let n = (n + e / 2) / e * e;
    match n {
        0..10_000 => n.to_string(),
        10_000..1_000_000 => format!("{} k", n / 1000),
        1_000_000..10_000_000 => format!("{:.1} M", n as f64 / 1e6),
        _ => format!("{} M", n / 1_000_000),
    }
}

/// What a finite-volume run of `case` around a part of `size` (m, when there is one) will cost on
/// the mesh that `status` tells about (the solver's: [`crate::mesh::status`]). None for the
/// lattice solver, and while the mesh's cells are not known (no part yet, or a mesh file that has
/// not been read).
pub fn estimate(case: &Case, status: &MeshStatus, size: Option<[f64; 3]>) -> Option<FvEstimate> {
    // another fidelity was picked since `status` was worked out
    let picked = level_of(case).filter(|l| status.level != Some(*l)).and_then(|l| status.levels.iter().find(|x| x.level == l));
    let (cells, exact) = match picked {
        Some(l) => (l.cells, false),
        None => match status.cells.filter(|_| status.up_to_date).or(status.in_memory) {
            Some(n) => (n, true),
            None => (status.planned_cells?, status.planned_exact),
        },
    };
    estimate_for(case, cells, exact, size, gpu_info)
}

/// [`estimate`] of the case at each fidelity, as picking it would leave the case. Empty when the
/// case has none to pick.
pub fn levels(case: &Case, status: &MeshStatus, size: Option<[f64; 3]>) -> Vec<(Level, FvEstimate)> {
    let now = level_of(case);
    status
        .levels
        .iter()
        .filter_map(|l| {
            if now == Some(l.level) {
                return Some((l.level, estimate(case, status, size)?));
            }
            let mut c = case.clone();
            set_level(&mut c, l.level).ok()?;
            Some((l.level, estimate_for(&c, l.cells, false, size, gpu_info)?))
        })
        .collect()
}

/// [`estimate`] for a mesh of `cells` cells, on the graphics card that `gpu` finds.
fn estimate_for(case: &Case, cells: usize, cells_exact: bool, size: Option<[f64; 3]>, gpu: impl Fn() -> Result<GpuInfo, String>) -> Option<FvEstimate> {
    if !case.solver.method.is_fv() {
        return None;
    }
    let kind = case.solver.method.run_kind();
    let in_time = kind == RunKind::Transient;
    let gpu_asked = case.solver.numerics.device == Some(RunDevice::Gpu);
    let card = place(case, cells, gpu);
    let threads = threads_for(case, cells);
    let (device, not_on_gpu) = match &card {
        Ok(g) => (format!("GPU: {}", g.name), None),
        Err(why) => (format!("CPU: {threads} thread{}", if threads == 1 { "" } else { "s" }), why.clone()),
    };
    let on_gpu = card.is_ok();
    let (least, most) = memory_per_cell(&case.solver.method);
    let speed = speed(Kind::of(case, on_gpu), card.as_ref().ok(), threads);
    let seconds_per_step = speed.map(|(rate, _)| cells as f64 / rate);
    let list = applicable(&case.stopping, kind);
    let limit = limits(case, size).into_iter().map(|(_, n)| n).min();
    let steps = match kind {
        RunKind::Steady => Some(limit.unwrap_or(if limits_run(&list, kind) { usize::MAX } else { STEADY_ITERATION_CAP })).filter(|n| *n < usize::MAX),
        _ => limit,
    };
    let wall =
        list.iter().filter(|c| c.enabled && c.logic == Logic::Or).filter_map(|c| if let StopKind::WallTime { seconds } = c.kind { Some(seconds) } else { None }).reduce(f64::min);
    let seconds = match (steps.zip(seconds_per_step).map(|(n, s)| n as f64 * s), wall) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    };
    // (a time that is as good as the longest one tells nothing)
    let seconds_at_least = earliest(&list).filter(|_| kind == RunKind::Steady).zip(seconds_per_step).map(|(n, s)| n * s).filter(|t| seconds.is_some_and(|most| *t < 0.9 * most));
    Some(FvEstimate {
        level: level_of(case),
        cells,
        cells_exact,
        memory: BASE_MEMORY + cells as u64 * most,
        least_memory: cells as u64 * least,
        device,
        on_gpu,
        not_on_gpu,
        gpu_asked,
        in_time,
        seconds_per_step,
        measured: speed.is_some_and(|s| s.1),
        steps,
        seconds,
        seconds_at_least,
        sooner: sooner(case, &list),
        like: None,
    })
}

/// The memory of a run, bytes a cell: the least it can do with, and what it holds when more is there. A run takes 2.5 kB with
/// the density-based solver and 3.3 kB with the pressure-based one (steady k-ω SST on 451,600 cells), and up to 1.6 kB more is
/// held from making the mesh: 4.2 to 4.9 kB in all with k-ω SST and the γ transition model on 42,000 to 73,000 cells.
pub(crate) fn memory_per_cell(method: &SolverMethod) -> (u64, u64) {
    if matches!(method, SolverMethod::FvDensity { .. }) {
        (2_000, 3_800)
    } else {
        (3_000, 4_900)
    }
}

/// What the program takes itself, bytes.
const BASE_MEMORY: u64 = 100_000_000;

/// What is wrong when a run that costs `e`, on the mesh `mesh`, takes more memory than is `left`: an error when the run would
/// be refused once its mesh is made (`memory_note` in [`crate::fv`]), else a warning. A fidelity of `levels` ([`levels`]) that
/// fits is its fix.
pub(crate) fn memory_issue(mesh: &str, e: &FvEstimate, levels: impl FnOnce() -> Vec<(Level, FvEstimate)>, left: Left) -> Option<CaseIssue> {
    let fit = left.fit(e.memory);
    if fit == Fit::Ram {
        return None;
    }
    let node = NodePath::new(&["meshes", mesh]);
    // (up to the colon it says enough for the line above the tree)
    let what = |much: &str| format!("{much} memory to run {}: it takes about {}, and this computer has {} left", e.cells_text(), memory::size(e.memory), memory::size(left.ram));
    let issue = if left.fit(e.least_memory) == Fit::No {
        CaseIssue::error(node, what("too little"))
    } else if fit == Fit::No {
        CaseIssue::warning(node, format!("{}. If it runs out, the system ends the program with every case that is open in it", what("hardly enough")))
    } else {
        CaseIssue::warning(node, format!("{}, so the disk stands in for the rest, which makes the run many times slower", what("hardly enough")))
    }
    .rule("mesh.memory");
    Some(match levels().into_iter().rev().find(|(l, x)| Some(*l) != e.level && x.memory <= left.ram) {
        Some((l, x)) => issue.fix(format!("Use the {} level ({})", l.label(), x.cells_text()), "case.level", serde_json::json!({ "level": l })),
        None => issue.hint("A mesh with larger cells, or a smaller domain, takes less."),
    })
}

/// The threads a run of `cells` cells takes ([`crate::run::spawn`]).
fn threads_for(case: &Case, cells: usize) -> usize {
    match case.solver.numerics.threads {
        Some(n) => n.max(1),
        None => FvNumerics::env_threads().unwrap_or_else(|| fluidcraft_fv::cores::threads_for_cells(cells, fluidcraft_fv::cores::auto_threads())),
    }
}

/// The limits among the stopping criteria of `case`, its part `size` across, that end a run by
/// themselves: the name of each with the step it ends the run at, where that is known before the run
/// starts. A limit on the time of a finite-volume run is known in steps when its time step is yours, or
/// the one the latest run picked, and stays the same all through.
pub(crate) fn limits(case: &Case, size: Option<[f64; 3]>) -> Vec<(String, usize)> {
    let kind = case.solver.method.run_kind();
    let one_step = || {
        let p = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics))?;
        (!p.time_step_varies() && p.time_step.value.is_finite() && p.time_step.value > 0.0).then_some(())
    };
    let clock = match kind {
        RunKind::Steady => None,
        // (one flow-through as the run counts it: at the speed of its inflow)
        RunKind::Transient => one_step().and_then(|_| crate::run::timing(case, size)),
        RunKind::Lattice => crate::run::timing(case, size),
    };
    let at = |c: &StopCriterion| match (&c.kind, clock) {
        (StopKind::Steps { steps }, _) => Some(*steps),
        (_, Some((dt, pass))) => c.step_limit(dt, pass),
        _ => None,
    };
    applicable(&case.stopping, kind).iter().filter(|c| c.enabled && c.logic == Logic::Or).filter_map(|c| Some((c.name.clone(), at(c)?))).collect()
}

/// The first iteration at which a report that has settled can end a steady run: its criterion waits
/// for a start, and for as many iterations as it looks back. None without such a criterion.
fn earliest(list: &ObjectList<StopCriterion>) -> Option<f64> {
    let from = |logic: Logic| {
        list.iter().filter(move |c| c.enabled && c.logic == logic).filter_map(|c| match c.kind {
            StopKind::Asymptotic { window, start, basis: Basis::Iterations, .. } => Some(start.max(window)),
            _ => None,
        })
    };
    // any one of them ends it, or all of those that count together
    from(Logic::Or).chain(from(Logic::And).reduce(f64::max)).reduce(f64::min)
}

/// Whether something else than a limit can end the runs of `case`, so that its limit is the most
/// they take.
pub fn ends_sooner(case: &Case) -> bool {
    !sooner(case, &applicable(&case.stopping, case.solver.method.run_kind())).is_empty()
}

/// When a criterion of kind `k` ends a run of `case`, in words: "\"Drag coefficient\" stays within 0.5 % over 100 iterations".
pub(crate) fn when(case: &Case, k: &StopKind) -> String {
    let percent = |v: f64| format!("{} %", (v * 100.0 * 1e6).round() / 1e6);
    match k {
        StopKind::Asymptotic { report, window, tolerance, relative, basis, .. } => {
            let steady = *basis == Basis::Iterations;
            let rest = if steady && *relative { case.rest_within(report, *tolerance) } else { String::new() };
            let within = if *relative { percent(*tolerance) + case.share_of(report) } else { format!("{tolerance}") };
            format!("\"{report}\" stays within {within}{rest} over {window} {}", if steady { "iterations" } else { "s" })
        }
        StopKind::Residual { equations, below } if equations.is_empty() => format!("every residual is below {below:e}"),
        StopKind::Residual { equations, below } => format!("the residuals of {} are below {below:e}", equations.join(", ")),
        StopKind::ReportLimit { report, value, above, .. } => format!("\"{report}\" is {} {value}", if *above { "above" } else { "below" }),
        other => other.describe(),
    }
}

/// What ends a run of `case` before its limit, in words, from the criteria `list` that it checks.
fn sooner(case: &Case, list: &ObjectList<StopCriterion>) -> Vec<String> {
    let on = |l: Logic| list.iter().filter(move |c| c.enabled && c.logic == l && c.kind.ends_run());
    let limit = |k: &StopKind| matches!(k, StopKind::Steps { .. } | StopKind::WallTime { .. } | StopKind::PhysicalTime { .. } | StopKind::FlowThroughs { .. });
    let mut out: Vec<String> = on(Logic::Or).filter(|c| !limit(&c.kind)).map(|c| when(case, &c.kind)).collect();
    let and: Vec<String> = on(Logic::And).map(|c| when(case, &c.kind)).collect();
    if !and.is_empty() {
        out.push(and.join(" and "));
    }
    out
}

// -------------------------------------------------------------------------------------- the device

/// The graphics card a run of `cells` cells goes to; else why it stays on the CPU (None: that is
/// where it belongs, with a small mesh, by your choice, or on a computer without a card).
fn place(case: &Case, cells: usize, gpu: impl Fn() -> Result<GpuInfo, String>) -> Result<GpuInfo, Option<String>> {
    if !case.solver.numerics.wants_gpu(cells) {
        return Err(None);
    }
    let asked = case.solver.numerics.device.is_some();
    let card = match gpu() {
        Ok(g) if !g.software || asked => g,
        Err(e) if asked => return Err(Some(format!("no graphics card was found ({e})"))),
        _ => return Err(None),
    };
    if let Some(what) = cpu_only(case) {
        return Err(Some(format!("the graphics card does not have {what} yet")));
    }
    if !card.f64 {
        return Err(Some(format!("{} has no 64-bit numbers in its shaders", card.name)));
    }
    Ok(card)
}

/// The first thing of `case` that the finite-volume solver does not have on the graphics card, in
/// a few words ("the γ transition model"); None when the run can go there. The solver decides for
/// itself when the run starts and tells all of it (`gpu_blockers` of `fluidcraft_fv`'s solvers);
/// this is its answer from the case alone, before there is a mesh.
pub fn cpu_only(case: &Case) -> Option<String> {
    let region = case.setup.regions.get(0)?;
    let p = case.setup.physics.by_name(&region.physics)?;
    let density_based = matches!(case.solver.method, SolverMethod::FvDensity { .. });
    if p.eulerian.is_some() {
        return Some("the Eulerian multiphase model".into());
    }
    if density_based {
        return None;
    }
    if let Some(m) = model_on_cpu(p) {
        return Some(m);
    }
    // k-ω SST has a viscosity of its own in every cell there, these two do not
    if let (Turbulence::SpalartAllmaras | Turbulence::RealizableKEpsilon, Phases::Single { material }) = (p.turbulence, &p.phases) {
        if case.setup.material(material).is_some_and(|m| m.non_newtonian.is_some()) {
            return Some(format!("the turbulence model {} with a fluid whose viscosity follows the shear rate", p.turbulence.label()));
        }
    }
    let gas = !p.equation_of_state.is_constant_density();
    let bodies = case.setup.moving_bodies();
    let bc = |f: &dyn Fn(&fluidcraft_case::setup::Boundary) -> bool| region.boundaries.iter().any(f);
    // (a run with a free surface does not take what one fluid alone does)
    let surface = p.free_surface();
    // two sides of a flow that repeats itself: one shifted onto the other is there, for one fluid
    let turned = |q: &PeriodicPair| matches!(q.transform, PeriodicTransform::Rotation { .. });
    let eddies = p.time == Time::Transient && p.turbulence.is_scale_resolving() && p.scale_resolving.as_ref().is_some_and(|s| s.synthetic_inflow);
    let damped = damping_applies(p) && p.free_surface_turbulence.as_ref().is_some_and(|f| f.interface_damping.is_some());
    // (a function that does not hold stops the run before it starts)
    let changes = |b: &fluidcraft_case::setup::Boundary| b.functions.iter().any(|f| b.check_function(&f.field, &f.expression, &case.parameter_values()).is_ok_and(|f| f.in_time()));
    let found: [(bool, &str); 30] = [
        (!case.setup.fsi.is_empty(), "structures that bend with the flow"),
        (!case.setup.solids.is_empty(), "solids that conduct heat"),
        (bodies, "bodies that move"),
        (p.waves.is_some(), "waves"),
        (p.surface_tension.is_some(), "surface tension"),
        (p.cavitation.is_some(), "cavitation"),
        (p.multiphase.is_some(), "more than two fluids"),
        (p.mixture.is_some(), "the mixture model"),
        (p.species.is_some(), "gases that mix"),
        (!p.scalars.is_empty(), "scalars carried by the flow"),
        (!p.fires.is_empty(), "fires"),
        (p.ventilation.is_some(), "age of air and comfort"),
        (p.solar.is_some(), "the sun's heat"),
        (p.film.is_some(), "a liquid film"),
        (p.energy.is_some() && !gas, "heat in a flow of constant density"),
        (gas && p.gravity.is_some(), "gravity in a compressible gas"),
        (!p.density.is_constant() && !gas, "a density that varies"),
        (!region.zones.is_empty(), "physics zones (porous media, trees, propeller disks, fans, rotating zones)"),
        (!region.interfaces.is_empty(), "mesh interfaces"),
        (region.periodic.iter().any(turned), "periodic pairs that are turned"),
        (surface && !region.periodic.is_empty(), "periodic pairs with a free surface"),
        (bc(&|b| matches!(b.kind, BoundaryKind::TotalPressureInlet { .. } | BoundaryKind::Outflow { .. })), "total-pressure inlets and flow-split outlets"),
        (!surface && bc(&|b| b.target_mass_flow.is_some() || b.backflow == Backflow::Prevent), "outlets that hold a mass flow or let nothing back in"),
        (!surface && bc(&|b| b.tables.speed.is_some() || b.tables.temperature.is_some()), "boundary values that follow a table in time"),
        (!surface && p.time == Time::Transient && bc(&changes), "boundary values that change with time"),
        (eddies, "eddies made at the inlet"),
        (bc(&|b| b.motion.as_ref().is_some_and(|m| !matches!(m, WallMotion::Slides { .. }))), "walls that turn"),
        (bc(&|b| b.roughness.is_some()), "rough walls"),
        (damped, "turbulence damped at the free surface"),
        (surface && p.full_viscous_stress, "the full viscous stress at the free surface"),
    ];
    if let Some((_, what)) = found.iter().find(|(is, _)| *is) {
        return Some((*what).into());
    }
    (!case.solver.numerics.frozen.is_empty()).then(|| "frozen equations".to_string())
}

/// The turbulence of `p` when the pressure-based and free-surface solvers have it on the CPU only.
fn model_on_cpu(p: &Continuum) -> Option<String> {
    let sr = p.scale_resolving.clone().unwrap_or_default();
    let (gas, surface) = (!p.equation_of_state.is_constant_density(), p.free_surface());
    let on_gpu = match p.turbulence {
        Turbulence::Laminar | Turbulence::KOmegaSst => true,
        // single-phase flow of constant density only
        Turbulence::SpalartAllmaras | Turbulence::RealizableKEpsilon => !gas && !surface,
        Turbulence::Les => !gas && !surface && sr.subgrid != SubgridModel::DynamicSmagorinsky,
        Turbulence::Des => !gas && sr.des_base == DesBase::KOmegaSst,
        _ => false,
    };
    if !on_gpu {
        return Some(match p.turbulence {
            Turbulence::KOmegaSstGamma => "the γ transition model".into(),
            Turbulence::KOmegaSstGammaReTheta => "the γ-Reθ transition model".into(),
            Turbulence::Les if sr.subgrid == SubgridModel::DynamicSmagorinsky => "the dynamic Smagorinsky model".into(),
            t => format!(
                "the turbulence model {}{}",
                t.label(),
                if surface {
                    " with a free surface"
                } else if gas {
                    " in a compressible gas"
                } else {
                    ""
                }
            ),
        });
    }
    // (a model that has no such correction runs without it)
    if p.curvature_correction.is_some() && fluidcraft_case::curvature::applies(p.turbulence) {
        return Some("the curvature correction of the turbulence model".into());
    }
    if p.qcr.is_some() {
        return Some("the quadratic relation (QCR) of the turbulence model".into());
    }
    None
}

// --------------------------------------------------------------------------------------- the speed

/// The kinds of runs whose speeds are not alike.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
struct Kind {
    gpu: bool,
    density_based: bool,
    free_surface: bool,
    in_time: bool,
}

impl Kind {
    fn of(case: &Case, gpu: bool) -> Kind {
        let p = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics));
        Kind {
            gpu,
            density_based: matches!(case.solver.method, SolverMethod::FvDensity { .. }),
            free_surface: p.is_some_and(|p| p.free_surface()),
            in_time: case.solver.method.run_kind() == RunKind::Transient,
        }
    }
}

/// Cells times iterations (or time steps) a second, and the CPU threads they were measured with.
fn measured() -> &'static Mutex<HashMap<Kind, (f64, usize)>> {
    static M: OnceLock<Mutex<HashMap<Kind, (f64, usize)>>> = OnceLock::new();
    M.get_or_init(Default::default)
}

/// Fewest iterations a run takes before its speed counts: the first ones are not like the rest.
const FEWEST_STEPS: usize = 10;

/// Remember how fast a run of `case` went, for the estimates of the next ones on this computer:
/// `steps` iterations (or time steps) on `cells` cells in `seconds`, on `threads` CPU threads.
pub fn record(case: &Case, gpu: bool, threads: usize, cells: usize, steps: usize, seconds: f64) {
    let rate = cells as f64 * steps as f64 / seconds;
    if steps < FEWEST_STEPS || !rate.is_finite() || rate <= 0.0 {
        return;
    }
    if let Ok(mut m) = measured().lock() {
        m.insert(Kind::of(case, gpu), (rate, threads));
    }
}

/// What the runs on this computer have measured.
#[derive(Default, Serialize, Deserialize)]
#[serde(default)]
struct Speeds {
    /// As [`measured`] has them.
    finite_volume: Vec<(Kind, f64, usize)>,
    /// Of runs whose fluid carries nothing: on a card or not, the collision, and the speed as
    /// [`fluidcraft::preflight::record_throughput`] takes it.
    lattice: Vec<(bool, fluidcraft::solver::Collision, f64)>,
    /// Of runs that carry heat, gases and smoke, with how many of them.
    carrying: Vec<(bool, fluidcraft::solver::Collision, usize, f64)>,
}

/// The speeds that runs on this computer have measured, of both solvers, as text for a later
/// session's [`use_speeds`].
pub fn speeds() -> String {
    let finite_volume = measured().lock().map(|m| m.iter().map(|(kind, (rate, threads))| (*kind, *rate, *threads)).collect()).unwrap_or_default();
    let (plain, carrying): (Vec<_>, Vec<_>) = fluidcraft::preflight::throughputs().into_iter().partition(|(_, _, things, _)| *things == 0);
    let lattice = plain.into_iter().map(|(gpu, collision, _, mlups)| (gpu, collision, mlups)).collect();
    serde_json::to_string(&Speeds { finite_volume, lattice, carrying }).unwrap_or_default()
}

/// Go by the speeds an earlier session on this computer measured ([`speeds`]), until runs of this
/// one measure them again. A text that is something else changes nothing.
pub fn use_speeds(text: &str) {
    let earlier: Speeds = serde_json::from_str(text).unwrap_or_default();
    if let Ok(mut m) = measured().lock() {
        for (kind, rate, threads) in earlier.finite_volume.into_iter().filter(|(_, rate, threads)| *rate > 0.0 && *threads > 0) {
            m.entry(kind).or_insert((rate, threads));
        }
    }
    let known = fluidcraft::preflight::throughputs();
    let plain = earlier.lattice.into_iter().map(|(gpu, collision, mlups)| (gpu, collision, 0, mlups));
    for (gpu, collision, things, mlups) in plain.chain(earlier.carrying) {
        if !known.iter().any(|(g, c, t, _)| (*g, *c, *t) == (gpu, collision, things)) {
            fluidcraft::preflight::record_throughput(gpu, collision, things, mlups);
        }
    }
}

/// How the speed grows with the threads: eight do about 1.5 times the work of four, as memory
/// and not arithmetic holds the solver back.
fn thread_gain(threads: usize) -> f64 {
    (threads as f64).powf(0.6)
}

/// Cells times iterations a second of a run of `kind` on `threads` CPU threads, and whether a run
/// here measured it (on as many threads or on others: a small mesh takes fewer, and you can set
/// them). A steady run has rough figures to start from, from the runs in VALIDATION.md and
/// tutorial 1: the pressure-based solver did 0.25 to 0.74 million on four threads (the figure is
/// near the low end, as it is for the longest a run can take), the density-based one 1.9 million
/// on eight; an RTX 4070 Ti about 4 and 15 million. A time step takes as many inner iterations as
/// it needs, so a run in time has none.
fn speed(kind: Kind, gpu: Option<&GpuInfo>, threads: usize) -> Option<(f64, bool)> {
    if let Some((rate, then)) = measured().lock().ok().and_then(|m| m.get(&kind).copied()) {
        let gain = if kind.gpu { 1.0 } else { thread_gain(threads) / thread_gain(then) };
        return Some((rate * gain, true));
    }
    if kind.in_time {
        return None;
    }
    let million = match gpu {
        None => thread_gain(threads) * if kind.density_based { 0.55 } else { 0.14 },
        Some(g) => {
            let card = if kind.density_based { 15.0 } else { 4.0 };
            card * if g.software {
                0.02
            } else if g.integrated {
                0.2
            } else {
                1.0
            }
        }
    };
    Some((million * 1e6, false))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft::case::{Edit, TimeScheme};
    use fluidcraft::tunnel::TunnelOpts;

    fn card() -> Result<GpuInfo, String> {
        Ok(GpuInfo { name: "Test card".into(), max_buffer: 1 << 30, software: false, integrated: false, f64: true })
    }

    fn none() -> Result<GpuInfo, String> {
        Err("none here".into())
    }

    fn physics(c: &mut Case) -> &mut Continuum {
        &mut c.setup.physics.0[0]
    }

    /// A new case, steady on the pressure-based solver, with `t` as its turbulence model.
    fn case(t: Turbulence) -> Case {
        let mut c = Case::starting(TunnelOpts::default());
        physics(&mut c).turbulence = t;
        c.solver.numerics.threads = Some(4);
        c
    }

    #[test]
    fn a_steady_run_says_the_longest_it_can_take_and_what_ends_it_sooner() {
        let mut c = case(Turbulence::KOmegaSst);
        let e = estimate_for(&c, 100_000, false, None, none).unwrap();
        assert_eq!((e.steps, e.in_time, e.level), (Some(STEADY_ITERATION_CAP), false, Some(Level::Standard)));
        assert_eq!(e.sooner, ["every residual is below 1e-5"]);
        let s = e.seconds_per_step.unwrap();
        assert!((e.seconds.unwrap() - 2000.0 * s).abs() < 1e-6 * e.seconds.unwrap());
        assert!(e.time_text().unwrap().starts_with("up to ") && e.time_text().unwrap().ends_with(" on the CPU"), "{:?}", e.time_text());
        assert_eq!((e.device.as_str(), e.cells_text().as_str()), ("CPU: 4 threads", "about 100 k cells"));
        // a Draft stops on the drag too, and after a quarter of the iterations
        set_level(&mut c, Level::Draft).unwrap();
        let d = estimate_for(&c, 100_000, false, None, none).unwrap();
        assert_eq!(d.steps, Some(500));
        assert!((d.seconds.unwrap() * 4.0 - e.seconds.unwrap()).abs() < 1e-6 * e.seconds.unwrap());
        assert!(
            d.sooner.contains(&"\"Drag coefficient\" stays within 1 % and the rest of the force within 4 % (2 % while it keeps rising or falling) over 100 iterations".to_string()),
            "{:?}",
            d.sooner
        );
        // its criterion looks at the drag from iteration 200: the shortest the run can be
        assert_eq!(d.seconds_at_least, d.seconds_per_step.map(|s| 200.0 * s));
        assert!(e.seconds_at_least.is_none(), "the residuals alone tell nothing about the time: {e:?}");
        assert_eq!(d.time_text(), Some(format!("{} on the CPU", between(d.seconds_at_least.unwrap(), d.seconds.unwrap()))));
        let (least, most) = (duration(d.seconds_at_least.unwrap()), duration(d.seconds.unwrap()));
        assert!(
            d.details().contains(&format!("At most 500 iterations ({most}).")) && d.details().contains(&format!("at the earliest after 200 iterations ({least}).")),
            "{}",
            d.details()
        );
        // a run of the case that had settled on such a mesh tells more: this one likely takes as many iterations
        let l = d.clone().with_like(Some((3, 230)));
        let as_long = duration(230.0 * d.seconds_per_step.unwrap());
        assert_eq!(l.time_text(), Some(format!("about {as_long} on the CPU, like run 3")));
        assert!(l.details().ends_with(&format!("\nRun 3 had settled after 230 iterations ({as_long}).")) && l.details().contains("At most 500"), "{}", l.details());
        assert_eq!((l.seconds, d.clone().with_like(None)), (d.seconds, d.clone()));
        // (one that took more iterations than this one may is no measure for it)
        assert!(d.clone().with_like(Some((3, 501))).like.is_none());
        // a wall-clock limit comes first when it is shorter
        c.stopping.add(StopCriterion::new(StopKind::WallTime { seconds: 5.0 }));
        assert_eq!(estimate_for(&c, 100_000, false, None, none).unwrap().seconds, Some(5.0));
        // nothing but the limit: it lasts as long as that says
        c.stopping.0.retain(|s| matches!(s.kind, StopKind::Steps { .. }));
        assert!(estimate_for(&c, 100_000, true, None, none).unwrap().time_text().unwrap().starts_with("about "));
        // no limit at all: the safety limit of every steady run
        c.stopping.0.clear();
        assert_eq!(estimate_for(&c, 100_000, true, None, none).unwrap().steps, Some(STEADY_ITERATION_CAP));
    }

    #[test]
    fn the_run_goes_to_the_graphics_card_when_it_can() {
        let at = |c: &Case, n: usize, g: fn() -> Result<GpuInfo, String>| estimate_for(c, n, true, None, g).unwrap();
        let sst = case(Turbulence::KOmegaSst);
        let e = at(&sst, 200_000, card);
        assert!(e.on_gpu && e.not_on_gpu.is_none() && e.device == "GPU: Test card", "{e:?}");
        assert!(e.seconds < at(&sst, 200_000, none).seconds);
        // a small mesh belongs on the CPU: nothing to explain
        let small = at(&sst, 20_000, card);
        assert!(!small.on_gpu && small.not_on_gpu.is_none(), "{small:?}");
        // the model FluidCraft picks for a body with laminar runs stays on the CPU, and the estimate says so
        let mut gamma = case(Turbulence::KOmegaSstGamma);
        let e = at(&gamma, 200_000, card);
        assert_eq!(e.not_on_gpu.as_deref(), Some("the graphics card does not have the γ transition model yet"));
        assert!(!e.on_gpu && e.problem().is_none(), "you did not ask for the card: {e:?}");
        assert!(at(&gamma, 200_000, none).not_on_gpu.is_none(), "a computer without a card has nothing to explain");
        gamma.solver.numerics.set_device(Some(RunDevice::Gpu));
        assert!(at(&gamma, 200_000, card).problem().unwrap().contains("γ transition model"));
        // asked for, and none there
        let mut asked = sst;
        asked.solver.numerics.set_device(Some(RunDevice::Gpu));
        assert!(at(&asked, 20_000, none).problem().unwrap().contains("no graphics card was found"));
        assert!(at(&asked, 20_000, card).on_gpu, "a small mesh goes there when you ask");
    }

    #[test]
    fn a_run_here_measures_the_speed_of_the_next() {
        // the density-based solver: no other test here asks for its speed
        let mut c = Case::starting(TunnelOpts::default());
        c.apply(Edit::SetSolver { method: SolverMethod::FvDensity { time: TimeScheme::Steady, flux: Default::default() } }).unwrap();
        c.solver.numerics.threads = Some(4);
        assert!(!estimate_for(&c, 100_000, true, None, none).unwrap().measured);
        record(&c, false, 4, 100_000, 3, 1.0);
        assert!(!estimate_for(&c, 100_000, true, None, none).unwrap().measured, "three iterations tell too little");
        record(&c, false, 4, 100_000, 50, 10.0);
        let e = estimate_for(&c, 200_000, true, None, none).unwrap();
        assert!(e.measured && (e.seconds_per_step.unwrap() - 0.4).abs() < 1e-9, "{e:?}");
        // more threads, less time; the card keeps its own figure
        c.solver.numerics.threads = Some(8);
        assert!(estimate_for(&c, 200_000, true, None, none).unwrap().seconds_per_step.unwrap() < 0.3);
        assert!(!estimate_for(&c, 200_000, true, None, card).unwrap().measured);
        // whoever chose the threads: a small mesh ran on one, a larger one takes eight by itself
        let kind = Kind { gpu: false, density_based: true, free_surface: true, in_time: false };
        measured().lock().unwrap().insert(kind, (1e6, 1));
        assert_eq!(speed(kind, None, 1), Some((1e6, true)));
        assert!((speed(kind, None, 8).unwrap().0 / 1e6 - 8f64.powf(0.6)).abs() < 1e-9);
    }

    #[test]
    fn a_speed_measured_in_one_session_is_known_in_the_next() {
        use fluidcraft::preflight::throughput;
        use fluidcraft::solver::Collision;
        // (a kind of run that no other test here measures; one in time has no rough figure)
        let kind = Kind { gpu: true, density_based: true, free_surface: true, in_time: true };
        let set = |rate: Option<f64>| {
            let mut m = measured().lock().unwrap();
            m.remove(&kind);
            m.extend(rate.map(|r| (kind, (r, 1))));
        };
        set(Some(2.5e6));
        let kept = speeds();
        set(None);
        assert_eq!(speed(kind, None, 1), None);
        use_speeds(&kept);
        assert_eq!(speed(kind, None, 1), Some((2.5e6, true)));
        // what this session measures itself stands
        set(Some(4e6));
        use_speeds(&kept);
        assert_eq!(speed(kind, None, 1), Some((4e6, true)));
        // a run on the lattice, on the graphics card
        let on_card = |things: usize| throughput(Some(&card().unwrap()), Collision::Cumulant, things);
        assert!(!on_card(0).1);
        use_speeds(r#"{"lattice": [[true, "cumulant", 812.0]]}"#);
        assert_eq!(on_card(0), (812.0, true));
        assert!(speeds().contains("812"), "{}", speeds());
        // with smoke in the air, which takes its own time
        assert!(on_card(1).0 < 812.0);
        use_speeds(r#"{"carrying": [[true, "cumulant", 1, 391.0]]}"#);
        assert_eq!((on_card(0).0, on_card(1)), (812.0, (391.0, true)));
        assert!(speeds().contains("391"), "{}", speeds());
        // a text that is something else, or speeds nothing can run at
        set(None);
        let nothing = kept.replace("2500000.0", "0.0");
        assert_ne!(nothing, kept);
        for text in ["", "[]", r#"{"finite_volume": 3}"#, &nothing] {
            use_speeds(text);
            assert_eq!(speed(kind, None, 1), None, "{text}");
        }
    }

    #[test]
    fn a_picked_level_counts_before_the_mesh_is_looked_at_again() {
        use crate::mesh::LevelCells;
        let mut c = case(Turbulence::KOmegaSst);
        let levels = Level::ALL.into_iter().zip([10_000, 40_000, 160_000]).map(|(level, cells)| LevelCells { level, cells }).collect();
        let mut st = MeshStatus { planned_cells: Some(40_000), level: Some(Level::Standard), levels, ..Default::default() };
        let cells = |c: &Case, st: &MeshStatus| estimate(c, st, None).map(|e| (e.cells, e.cells_exact)).unwrap();
        assert_eq!(cells(&c, &st), (40_000, false));
        // the mesh a run made of these sizes is still in memory, or it was generated: its own count
        st.in_memory = Some(38_500);
        assert_eq!(cells(&c, &st), (38_500, true));
        (st.in_memory, st.cells, st.up_to_date) = (None, Some(38_500), true);
        assert_eq!(cells(&c, &st), (38_500, true));
        // another level: not the count of the mesh made for the one before
        set_level(&mut c, Level::Final).unwrap();
        assert_eq!(cells(&c, &st), (160_000, false));
        assert_eq!(
            self::levels(&c, &st, None).iter().map(|(l, e)| (*l, e.cells)).collect::<Vec<_>>(),
            [(Level::Draft, 10_000), (Level::Standard, 40_000), (Level::Final, 160_000)]
        );
    }

    /// A pump of 22 million cells was to run on a computer with 15 GB of memory, and nothing was said before its mesh was made.
    #[test]
    fn a_run_that_does_not_fit_in_the_memory_is_told_before_it_starts() {
        const GB: u64 = 1_000_000_000;
        let mut c = case(Turbulence::KOmegaSst);
        set_level(&mut c, Level::Standard).unwrap();
        let at = |cells: usize| estimate_for(&c, cells, false, None, none).unwrap();
        let levels = [(Level::Draft, at(2_800_000)), (Level::Standard, at(22_000_000)), (Level::Final, at(170_000_000))];
        let told = |cells: usize, ram: u64, all: u64| memory_issue("Automated", &at(cells), || levels.to_vec(), Left { ram: ram * GB, all: all * GB });
        assert!(told(2_800_000, 15, 15).is_none());
        let i = told(22_000_000, 15, 20).unwrap();
        assert_eq!((i.is_error(), i.node.0.as_str()), (true, "meshes/Automated"));
        assert_eq!(i.message, "too little memory to run about 22 M cells: it takes about 108 GB, and this computer has 15.0 GB left");
        let f = i.fix.unwrap();
        assert_eq!((f.label.as_str(), f.command.as_str(), &f.params), ("Use the Draft level (about 2.8 M cells)", "case.level", &serde_json::json!({"level": "draft"})));
        // it is refused by the least it can do with, as the run would be
        assert!(told(5_100_000, 15, 15).unwrap().is_error());
        let i = told(4_900_000, 15, 15).unwrap();
        assert!(!i.is_error() && i.message.ends_with("the system ends the program with every case that is open in it"), "{}", i.message);
        let i = told(4_000_000, 15, 40).unwrap();
        assert!(!i.is_error() && i.message.contains("the disk stands in for the rest"), "{}", i.message);
        // no fidelity fits
        assert!(told(4_000_000, 8, 8).unwrap().fix.is_none());
    }

    #[test]
    fn a_run_in_time_has_no_time_until_one_has_gone_here() {
        let mut c = Case::starting(TunnelOpts::default());
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: Default::default() } }).unwrap();
        c.solver.numerics.threads = Some(4);
        let size = Some([1.0, 1.0, 1.0]);
        let e = estimate_for(&c, 100_000, true, size, none).unwrap();
        assert!(e.in_time && e.time_text().is_none() && e.steps.is_none(), "{e:?}");
        assert!(e.details().contains("known once a run in time has gone here"), "{}", e.details());
        // its time step known, and one run measured: 3 flow-throughs of 8 m at the tunnel's speed
        physics(&mut c).time_step.set(0.0123);
        record(&c, false, 4, 100_000, 20, 40.0);
        let e = estimate_for(&c, 100_000, true, size, none).unwrap();
        assert_eq!(e.steps, Some((3.0 * 8.0 / c.tunnel.speed / 0.0123).ceil() as usize));
        assert!((e.seconds.unwrap() - 2.0 * e.steps.unwrap() as f64).abs() < 1e-6, "{e:?}");
        // a set-up of its own, whose inlet is slower than the tunnel's speed: the flow takes longer
        for b in c.setup.regions.0[0].boundaries.0.iter_mut() {
            if let fluidcraft_case::setup::BoundaryKind::Inlet { speed, .. } = &mut b.kind {
                *speed = 0.1 * c.tunnel.speed;
            }
        }
        let slow = estimate_for(&c, 100_000, true, size, none).unwrap();
        assert_eq!(slow.steps, Some((3.0 * 8.0 / (0.1 * c.tunnel.speed) / 0.0123).ceil() as usize));
    }

    #[test]
    fn a_time_between_two_names_the_unit_once() {
        assert_eq!(
            [between(145.0, 967.0), between(25.0, 63.0), between(25.0, 125.0), between(3000.0, 9000.0), between(118.0, 122.0)],
            ["2 to 16 min", "25 to 63 s", "25 s to 2 min", "50 min to 2.5 h", "about 2 min"]
        );
    }

    #[test]
    fn criteria_that_count_together_wait_for_the_last_of_them() {
        let watch = |logic, start: f64, window: f64| StopCriterion {
            logic,
            ..StopCriterion::new(StopKind::Asymptotic { report: "Drag".into(), window, tolerance: 0.01, relative: true, start, basis: Basis::Iterations })
        };
        let of = |v: Vec<StopCriterion>| earliest(&ObjectList(v));
        assert_eq!(of(vec![]), None);
        assert_eq!(of(vec![watch(Logic::Or, 200.0, 100.0), watch(Logic::Or, 50.0, 300.0)]), Some(200.0));
        assert_eq!(of(vec![watch(Logic::And, 200.0, 100.0), watch(Logic::And, 50.0, 300.0)]), Some(300.0));
        assert_eq!(of(vec![watch(Logic::And, 200.0, 100.0), watch(Logic::And, 50.0, 300.0), watch(Logic::Or, 250.0, 10.0)]), Some(250.0));
    }

    #[test]
    fn estimated_counts_have_two_digits() {
        assert_eq!([54_453, 999, 7, 99_600, 1_240_512, 23_456_789].map(rough), ["54 k", "1000", "7", "100 k", "1.2 M", "23 M"]);
    }
}
