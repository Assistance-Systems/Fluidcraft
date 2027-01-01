// SPDX-License-Identifier: AGPL-3.0-or-later
//! What a run will cost before it starts (WP-UX-07, UX-16): grid size, memory, the device it
//! will really run on, and how long it will take; and the three fidelity levels Draft,
//! Standard and Final that pick the grid and run length for a promised time.
//!
//! The time is `cells × steps / throughput`. Throughput starts from a rough built-in model per
//! device and collision model and is replaced by what this computer measured once a run has
//! gone ([`record_throughput`]), so the second estimate is much better than the first.

use crate::case::{converged_default, step_limit, Basis, Case, Logic, MeshKind, PolySource, Precision, RunKind, SolverMethod, StopCriterion, StopKind, STEADY_ITERATION_CAP};
use crate::geometry::Grid;
use crate::solver::Collision;
use crate::tunnel::{grids_of, lattice_speed, level_cells, memory_of, most_across, InitMode, TunnelOpts};
use fluidcraft_case::regime::{self, Passage};
use fluidcraft_case::roughness::length_text;
use fluidcraft_case::setup::{Continuum, MeshLength, MeshLevel};
use fluidcraft_case::{Input, Resolved, Source};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

/// How much accuracy to buy with run time. Each level sets the grid and the run length: for the
/// lattice Boltzmann solver the cells across the part and the flow-throughs, for a finite-volume
/// run the cell sizes of its automated mesh, how closely the drag settles before a steady run
/// stops and the most iterations it takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Level {
    /// A rough answer in a few minutes, to check the set-up.
    Draft,
    /// A usable answer: the grid most validation cases use.
    Standard,
    /// A finer grid and a longer run, for numbers you hand over and to tell which of two designs is better.
    Final,
}

impl Level {
    pub const ALL: [Level; 3] = [Level::Draft, Level::Standard, Level::Final];

    /// The next level up, whose result is worth more; none above Final.
    pub fn finer(self) -> Option<Level> {
        match self {
            Level::Draft => Some(Level::Standard),
            Level::Standard => Some(Level::Final),
            Level::Final => None,
        }
    }

    /// Grid cells across the part's largest frontal dimension.
    pub fn cells(self) -> usize {
        match self {
            Level::Draft => 16,
            Level::Standard => 32,
            Level::Final => 48,
        }
    }

    /// Times the flow passes through the tunnel.
    pub fn flow_throughs(self) -> f64 {
        match self {
            Level::Draft => 2.0,
            Level::Standard => 3.0,
            Level::Final => 4.0,
        }
    }

    /// The most iterations of a steady finite-volume run: a Draft is a first look, also when the
    /// drag never quite settles; the others have as many as every steady run.
    pub fn iterations(self) -> usize {
        match self {
            Level::Draft => 500,
            Level::Standard | Level::Final => STEADY_ITERATION_CAP,
        }
    }

    /// How closely the drag settles before a steady finite-volume run stops: it varies by no more
    /// than this share of its mean over 100 iterations.
    pub fn settles_within(self) -> f64 {
        match self {
            Level::Draft => 0.01,
            Level::Standard => 0.005,
            Level::Final => 0.002,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Level::Draft => "Draft",
            Level::Standard => "Standard",
            Level::Final => "Final",
        }
    }

    /// What the level is for, in plain words.
    pub fn purpose(self) -> &'static str {
        match self {
            Level::Draft => "a rough answer in minutes, to check the set-up",
            Level::Standard => "a usable answer on a medium grid",
            Level::Final => "a fine grid and a longer run, for numbers you hand over and to tell which of two designs is better",
        }
    }

    /// The level whose grid and run length these are, if any.
    pub fn of(cells: usize, flow_throughs: Option<f64>) -> Option<Level> {
        Level::ALL.into_iter().find(|l| l.cells() == cells && flow_throughs.is_none_or(|f| (f - l.flow_throughs()).abs() < 1e-9))
    }
}

impl From<Level> for MeshLevel {
    fn from(l: Level) -> MeshLevel {
        match l {
            Level::Draft => MeshLevel::Draft,
            Level::Standard => MeshLevel::Standard,
            Level::Final => MeshLevel::Final,
        }
    }
}

impl From<MeshLevel> for Level {
    fn from(l: MeshLevel) -> Level {
        match l {
            MeshLevel::Draft => Level::Draft,
            MeshLevel::Standard => Level::Standard,
            MeshLevel::Final => Level::Final,
        }
    }
}

/// The run length from the stopping criteria in flow-throughs, when the first enabled
/// flow-through criterion sets it.
pub fn flow_throughs_of(stopping: &crate::case::ObjectList<StopCriterion>) -> Option<f64> {
    stopping.iter().filter(|c| c.enabled && c.logic == Logic::Or).find_map(|c| match c.kind {
        StopKind::FlowThroughs { passes } => Some(passes),
        _ => None,
    })
}

/// Whether `case` has a fidelity to pick: it runs on a lattice, an automated mesh or a sea's mesh
/// plan. A block mesh and a mesh made elsewhere have the cells they were given.
pub fn takes_level(case: &Case) -> bool {
    match case.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Lattice { .. }) => !case.solver.method.is_fv(),
        Some(MeshKind::Polyhedral { source: PolySource::Automated { .. } }) => case.solver.method.is_fv(),
        _ => false,
    }
}

/// Where the size of the cells on the walls is kept in an automated mesh that has one in metres.
const SURFACE_CELL_SIZE: &str = "controls.surface_size.metres";

/// The cell sizes that a fidelity gives an automated mesh and that somebody gave the one of `case`: what each is called, its
/// field and the size, m. A share of the base size is none: it goes along with it.
fn own_sizes(case: &Case) -> Vec<(&'static str, &'static str, f64)> {
    let Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, controls, .. } }) = case.active_mesh().map(|m| &m.kind) else { return vec![] };
    let own = |l: Option<MeshLength>| match l {
        Some(MeshLength::Metres(m)) => Some(m),
        _ => None,
    };
    let sizes = [
        ("base size", "base_size", (*base_size > 0.0).then_some(*base_size)),
        ("surface cell size", SURFACE_CELL_SIZE, own(controls.surface_size)),
        ("wake cell size", "controls.wake_size.metres", own(controls.wake_size)),
        ("minimum surface size", "controls.min_surface_size.metres", own(controls.min_surface_size)),
    ];
    sizes.into_iter().filter_map(|(name, field, size)| Some((name, field, size?))).collect()
}

/// The cell size on the walls that somebody gave the automated mesh of `case`: every fidelity has the same one then.
pub fn own_surface_size(case: &Case) -> Option<f64> {
    own_sizes(case).into_iter().find(|s| s.1 == SURFACE_CELL_SIZE).map(|s| s.2)
}

/// The fidelity `case` is set to; `None` when you gave it cell sizes or a run length of your own, or
/// when it has none to pick ([`takes_level`]).
pub fn level_of(case: &Case) -> Option<Level> {
    mesh_level(case).filter(|_| own_sizes(case).is_empty() || crate::wind_site::sized(case))
}

/// The fidelity that the grid of `case` is made for, also where some of its cells have a size of your own ([`level_of`] has none
/// then); `None` for a base size of your own, which decides all the others.
pub fn mesh_level(case: &Case) -> Option<Level> {
    if !takes_level(case) {
        return None;
    }
    if case.meshes_from_sea_plan() && case.solver.method.is_fv() {
        return case.setup.regions.get(0).and_then(|r| r.sea_mesh.as_ref()).map(|m| m.level.into());
    }
    // (the cells for the wind round buildings are the place's own, at a fidelity all the same)
    let sized = crate::wind_site::sized(case);
    match &case.active_mesh()?.kind {
        MeshKind::Lattice { .. } if sized => {
            let passes = flow_throughs_of(&case.stopping);
            Level::ALL.into_iter().find(|l| passes == Some(l.flow_throughs()))
        }
        MeshKind::Lattice { cells } => Level::of(*cells, flow_throughs_of(&case.stopping)),
        MeshKind::Polyhedral { source: PolySource::Automated { base_size, controls, .. } } => (*base_size <= 0.0 || sized).then(|| controls.level.into()),
        MeshKind::Polyhedral { .. } => None,
    }
}

/// Give `case` the grid and run length of `level`, and say what changed, in words. A lattice gets
/// the level's cells across the part, and the run stops after the level's flow-throughs (the
/// first flow-through criterion is changed, or one is added). An automated mesh gets the level's
/// cell sizes (those of your own become automatic); a steady run then stops when the drag settles
/// as closely as the level asks ([`Level::settles_within`]), or after its most iterations
/// ([`Level::iterations`]) when a step limit ends it, and one in time after the level's
/// flow-throughs when flow-throughs do. Fails for a mesh whose cells are given: a block, or a
/// mesh made elsewhere; a sea's mesh plan has a level of its own (`case.level` sets it). The cells of a
/// study of the wind round buildings ([`crate::wind_site`]) stay sized by the buildings.
pub fn set_level(case: &mut Case, level: Level) -> Result<String, String> {
    let sized = crate::wind_site::sized(case);
    let own = own_sizes(case);
    let said = grid_and_length(case, level)?;
    if let Some(cells) = sized.then(|| crate::wind_site::resize(case, level)).flatten() {
        return Ok(format!("{}: {cells} ({})", level.label(), level.purpose()));
    }
    // sizes of your own go back to automatic, with the formulas they follow
    let mesh = case.solver.mesh.clone();
    let node = format!("meshes/{mesh}");
    let own: Vec<String> = own
        .into_iter()
        .map(|(name, field, size)| {
            let by = case.binding(&node, field).map(|b| format!(" (= {})", b.expression)).unwrap_or_default();
            case.bindings.retain(|b| !b.is_at(&node, field));
            format!("{name} {}{by}", length_text(size))
        })
        .collect();
    for m in case.meshes.0.iter_mut().filter(|m| m.name == mesh) {
        if let MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } = &mut m.kind {
            for size in [&mut controls.surface_size, &mut controls.wake_size, &mut controls.min_surface_size] {
                *size = size.filter(|s| matches!(s, MeshLength::PercentOfBase(_)));
            }
        }
    }
    Ok(if own.is_empty() { said } else { format!("{said}. What was set by hand is automatic again: {}", own.join(", ")) })
}

/// [`set_level`] for a comparison of two cases: the cell sizes of your own stay, but for the base size.
pub fn size_for(case: &mut Case, level: Level) -> Result<String, String> {
    match crate::wind_site::sized(case) {
        true => set_level(case, level),
        false => grid_and_length(case, level),
    }
}

/// [`set_level`], by the size of the parts alone.
fn grid_and_length(case: &mut Case, level: Level) -> Result<String, String> {
    let i = case.meshes.find(&case.solver.mesh).ok_or_else(|| format!("the solver's mesh \"{}\" does not exist", case.solver.mesh))?;
    let sea = case.meshes_from_sea_plan();
    let m = case.meshes.get_mut(i).expect("found");
    let name = m.name.clone();
    match &mut m.kind {
        MeshKind::Lattice { cells } => {
            *cells = level.cells();
            case.tunnel.cells = level.cells();
            let passes = level.flow_throughs();
            case.tunnel.flow_throughs = passes;
            if !run_for(case, passes) {
                case.stopping.add(StopCriterion::new(StopKind::FlowThroughs { passes }));
            }
            Ok(format!("{}: {} cells across the part, {} flow-throughs ({})", level.label(), level.cells(), passes, level.purpose()))
        }
        MeshKind::Polyhedral { source: PolySource::Automated { base_size, controls, .. } } if !sea => {
            *base_size = 0.0;
            controls.level = level.into();
            let grid = match level {
                Level::Draft => "cells twice the Standard size",
                Level::Standard => "the Standard cell sizes",
                Level::Final => "cells half the Standard size",
            };
            let length = match case.solver.method.run_kind() {
                RunKind::Steady => iterate_for(case, level),
                _ => run_for(case, level.flow_throughs()).then(|| format!("{} flow-throughs", level.flow_throughs())),
            };
            Ok(format!("{}: {grid}{} ({})", level.label(), length.map(|l| format!(", {l}")).unwrap_or_default(), level.purpose()))
        }
        MeshKind::Polyhedral { .. } => {
            Err(format!("a fidelity level sizes the lattice or an automated mesh; the solver runs on \"{name}\", whose cells are given: change them on the mesh, or use an automated mesh (solver.use_mesh)"))
        }
    }
}

/// Bring the fidelity `level` of the solver a case ran on to the mesh of the one it runs on now.
/// A mesh with sizes of its own keeps them, and so does a run with a length of its own.
pub(crate) fn carry_level(case: &mut Case, level: Level) {
    // (a lattice still has the cells of one level when the run in time before it has the
    // flow-throughs of another: that is no size of your own)
    let sized = match case.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Lattice { cells }) => takes_level(case) && Level::of(*cells, None).is_some() && flow_throughs_of(&case.stopping).is_none_or(of_a_level),
        _ => level_of(case).is_some(),
    };
    if !sized || level_of(case) == Some(level) {
        return;
    }
    if !case.solver.method.is_fv() {
        let _ = set_level(case, level);
        return;
    }
    let mesh = case.solver.mesh.clone();
    for m in case.meshes.0.iter_mut().filter(|m| m.name == mesh) {
        if let MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } = &mut m.kind {
            controls.level = level.into();
        }
    }
}

/// Whether some level lets a run in time last `passes` flow-throughs.
fn of_a_level(passes: f64) -> bool {
    Level::ALL.iter().any(|l| l.flow_throughs() == passes)
}

/// Let a run in time last `passes` flow-throughs: the first flow-through criterion that alone
/// stops the run says so. False when there is none.
fn run_for(case: &mut Case, passes: f64) -> bool {
    let Some(c) = case.stopping.0.iter_mut().find(|c| c.logic == Logic::Or && matches!(c.kind, StopKind::FlowThroughs { .. })) else { return false };
    c.kind = StopKind::FlowThroughs { passes };
    c.enabled = true;
    true
}

/// The convergence criterion of `level` for a steady run: `report` stays within what it asks.
fn settled(report: &str, level: Level) -> StopKind {
    let mut kind = converged_default(report, RunKind::Steady, None);
    if let StopKind::Asymptotic { tolerance, .. } = &mut kind {
        *tolerance = level.settles_within();
    }
    kind
}

/// Give a steady run the length of `level`. It stops when the case's headline coefficient
/// ([`Case::headline_report`]) stays within what the level asks: the criterion that watches it
/// gets the level's tolerance, or one is added. The step limit that alone stops the run, when it
/// has one, takes the level's iterations; of several the lowest, and no other stops it sooner. A
/// criterion that is switched off stays off. Returns when the run stops, in words; `None` when
/// neither of the two does.
fn iterate_for(case: &mut Case, level: Level) -> Option<String> {
    watch_the_answer(case, level);
    let on = case.stopping.iter().any(|c| c.enabled && step_limit_alone(c).is_some());
    let mut limits: Vec<&mut usize> = vec![];
    for c in case.stopping.0.iter_mut().filter(|c| c.enabled == on && step_limit_alone(c).is_some()) {
        if let StopKind::Steps { steps } = &mut c.kind {
            limits.push(steps);
        }
    }
    limits.sort();
    if let Some((lowest, others)) = limits.split_first_mut() {
        **lowest = level.iterations();
        for steps in others {
            **steps = (**steps).max(level.iterations());
        }
    }
    steady_length(case)
}

/// The steps that criterion `c` alone ends a run after, on or off.
fn step_limit_alone(c: &StopCriterion) -> Option<usize> {
    match c.kind {
        StopKind::Steps { steps } if c.logic == Logic::Or => Some(steps),
        _ => None,
    }
}

/// When a steady run stops, in words: the criterion on the case's headline coefficient and the
/// step limit. `None` when neither of the two stops it.
pub(crate) fn steady_length(case: &Case) -> Option<String> {
    let headline = case.headline_report().map(|r| &r.name);
    let on = || case.stopping.iter().filter(|c| c.enabled && c.logic == Logic::Or);
    let settles = on().find_map(|c| match &c.kind {
        StopKind::Asymptotic { report, window, tolerance, relative: true, basis: Basis::Iterations, .. } if headline == Some(report) => {
            let (within, rest) = ((tolerance * 1e6).round() / 1e4, case.rest_within(report, *tolerance));
            Some(format!("stops when \"{report}\" stays within {within} %{}{rest} over {window} iterations", case.share_of(report)))
        }
        _ => None,
    });
    let most = on().filter_map(step_limit_alone).min().map(|steps| format!("after {steps} iterations"));
    match (settles, most) {
        (Some(s), Some(m)) => Some(format!("{s}, at the latest {m}")),
        (None, Some(m)) => Some(format!("stops {m}")),
        (s, None) => s,
    }
}

/// The solver of a steady run has moved from a mesh at fidelity `was` to another: what that
/// fidelity made of the run's length becomes the new mesh's. A mesh whose cells are given has no
/// fidelity, and its run goes on as long as FluidCraft suggests for any: until the drag settles as
/// closely as at Final. Criteria you made or changed stay, and one that is off stays off.
pub(crate) fn length_follows_the_mesh(case: &mut Case, was: Option<Level>) {
    let (was, now) = (was.unwrap_or(Level::Final), steady_level(case).unwrap_or(Level::Final));
    let headline = case.headline_report().map(|r| r.name.clone());
    for c in case.stopping.0.iter_mut().filter(|c| c.logic == Logic::Or) {
        c.kind = match &c.kind {
            StopKind::Steps { steps } if *steps == was.iterations() => StopKind::Steps { steps: now.iterations() },
            StopKind::Asymptotic { report, .. } if headline.as_ref() == Some(report) && c.kind == settled(report, was) => settled(report, now),
            _ => continue,
        };
    }
}

/// The first half of [`iterate_for`]: the criterion that watches what the run is mostly made for.
pub(crate) fn watch_the_answer(case: &mut Case, level: Level) {
    let Some(report) = case.headline_report().map(|r| r.name.clone()) else { return };
    let mine = |c: &StopCriterion| c.logic == Logic::Or && matches!(&c.kind, StopKind::Asymptotic { report: r, relative: true, basis: Basis::Iterations, .. } if *r == report);
    match case.stopping.0.iter_mut().find(|c| mine(c)) {
        Some(StopCriterion { kind: StopKind::Asymptotic { tolerance, .. }, .. }) => *tolerance = level.settles_within(),
        _ => {
            case.stopping.add(StopCriterion::new(settled(&report, level)));
        }
    }
}

/// The fidelity that gave the steady finite-volume run of `case` its length: its automated mesh's,
/// also when that has got a base size of your own since. None for any other run.
pub(crate) fn steady_level(case: &Case) -> Option<Level> {
    if case.solver.method.run_kind() != RunKind::Steady {
        return None;
    }
    match case.active_mesh().map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } }) if !case.meshes_from_sea_plan() => Some(controls.level.into()),
        _ => level_of(case),
    }
}

/// The fidelity that says how closely the report of criterion `c` settles: that of a steady
/// finite-volume run, for the criterion on the case's headline coefficient. None for the others.
pub fn level_of_criterion(case: &Case, c: &StopCriterion) -> Option<Level> {
    let StopKind::Asymptotic { report, relative: true, basis: Basis::Iterations, .. } = &c.kind else { return None };
    steady_level(case).filter(|_| c.logic == Logic::Or && case.headline_report().is_some_and(|r| r.name == *report))
}

/// Whether `c` is a criterion of a steady run just as `level` makes it.
pub(crate) fn made_by(level: Level, c: &StopCriterion) -> bool {
    match &c.kind {
        StopKind::Steps { .. } => *c == StopCriterion::new(StopKind::Steps { steps: level.iterations() }),
        StopKind::Asymptotic { report, .. } => *c == StopCriterion::new(settled(report, level)),
        _ => false,
    }
}

/// Give a case whose run has become steady, or has come to run in time, the length of the
/// fidelity its automated mesh has: a steady one that of a Draft or a Final (at Standard its
/// automatic criteria do), one in time the level's flow-throughs, unless you set your own.
pub(crate) fn follow_level(case: &mut Case) {
    let Some(level) = level_of(case).filter(|_| case.solver.method.is_fv()) else { return };
    if case.solver.method.run_kind() == RunKind::Steady {
        if level != Level::Standard {
            iterate_for(case, level);
        }
    } else if flow_throughs_of(&case.stopping).is_some_and(of_a_level) {
        run_for(case, level.flow_throughs());
    }
}

/// Reynolds number above which the automatic collision model is the cumulant one.
pub const CUMULANT_ABOVE_RE: f64 = 1e4;

/// Plain name of a collision model, with its velocity set.
pub fn collision_label(c: Collision) -> &'static str {
    match c {
        Collision::Trt => "TRT (D3Q19)",
        Collision::Cumulant => "cumulant (D3Q27)",
    }
}

/// The collision model FluidCraft picks for a Reynolds number, as an explainable value.
pub fn auto_collision(re: f64) -> Resolved<Collision> {
    let value = if re > CUMULANT_ABOVE_RE { Collision::Cumulant } else { Collision::Trt };
    Resolved::auto(
        value,
        "lbm.collision.reynolds",
        "cumulant (D3Q27) above Reynolds number 10 000, else TRT (D3Q19): the cumulant model stays stable on coarse grids at high Reynolds numbers (turbulent flow is not validated yet); TRT is cheaper and validated for laminar flow",
        vec![Input::new("Reynolds number", format!("{re:.3e}")).at("physics/fluid")],
    )
}

/// The choice a case starts with before a part is known: TRT was the default, so it is
/// automatic; cumulant was picked (in files from before automatic choice) and stays.
pub fn initial_collision(c: Collision) -> Resolved<Collision> {
    match c {
        Collision::Trt => Resolved { value: Collision::Trt, ..auto_collision(0.0) }.without_inputs(),
        other => Resolved::user(other),
    }
}

trait NoInputs {
    fn without_inputs(self) -> Self;
}

impl NoInputs for Resolved<Collision> {
    fn without_inputs(mut self) -> Self {
        if let Source::Auto { inputs, .. } = &mut self.source {
            *inputs = vec![Input::new("Reynolds number", "not known until a part is loaded")];
        }
        self
    }
}

/// Keep the solver's collision model and its explanation in step. A model that differs from
/// the last automatic choice was picked by the user (in the solver panel, `solver.set` or
/// `case.set`) and is locked; an unlocked one follows the Reynolds number of the part of
/// `size` (metres; `None` while no part is loaded), or of the gas over a fire where that is larger.
/// Does nothing for other solvers.
pub fn refresh_collision(case: &mut Case, size: Option<[f64; 3]>) {
    let over_a_fire = if matches!(case.solver.method, SolverMethod::Lbm { .. }) { crate::carried::plume_reynolds(case) } else { None };
    let SolverMethod::Lbm { collision, .. } = &mut case.solver.method else { return };
    let choice = case.solver.collision_choice.get_or_insert_with(|| initial_collision(*collision));
    if *collision != choice.value {
        *choice = Resolved::user(*collision);
        return;
    }
    if choice.locked {
        return;
    }
    if let Some(size) = size {
        let l = size[1].max(size[2]);
        if l > 0.0 && case.tunnel.nu > 0.0 {
            let wind = case.tunnel.speed * l / case.tunnel.nu;
            *choice = auto_collision(wind);
            if let Some(re) = over_a_fire.filter(|re| *re > wind) {
                *choice = auto_collision(re);
                if let Source::Auto { inputs, .. } = &mut choice.source {
                    *inputs = vec![Input::new("Reynolds number of the gas over the fire", format!("{re:.3e}")).at("physics/fluid")];
                }
            }
            *collision = choice.value;
        }
    }
}

/// Keep the physics' turbulence model in step with its choice for a finite-volume run. A
/// model you picked stays; an automatic one follows the flow regime (laminar, transition model
/// or fully turbulent, [`fluidcraft_case::regime`]) from the Reynolds number on the part's
/// length along the flow (the tunnel's x; `size` in metres, `None` while no part is loaded), the
/// inlet's turbulence intensity and whether a wall is rough. Physics with a free surface keeps its
/// model: transition with a free surface is not validated. Does nothing for the lattice Boltzmann
/// solver.
pub fn refresh_turbulence(case: &mut Case, size: Option<[f64; 3]>) {
    let nu = case.tunnel.nu;
    let re = size.map(|s| s[0]).filter(|l| *l > 0.0 && nu > 0.0).map(|l| case.tunnel.speed.abs() * l / nu);
    follow_turbulence(case, |c, tu, rough| c.refresh_turbulence(re, tu, rough));
}

/// [`refresh_turbulence`] for the fluid inside the parts, whose regime follows from `passage`, where
/// it flows fastest (`None`: nothing says how much of it comes in).
pub fn refresh_passage_turbulence(case: &mut Case, passage: Option<Passage>) {
    follow_turbulence(case, |c, _, _| c.follow_turbulence(Some(regime::passage_turbulence(passage))));
}

/// [`refresh_turbulence`] where nothing blows, and the fluid rises along parts that make heat with a `rayleigh` number on
/// their height.
pub fn refresh_rising_turbulence(case: &mut Case, rayleigh: f64) {
    follow_turbulence(case, |c, _, _| c.follow_turbulence(Some(regime::rising_turbulence(rayleigh))));
}

/// Let `refresh` pick the model of each physics it may be picked for, by the turbulence intensity of
/// its inflow and whether a wall is rough, and the solver follow when one changed.
fn follow_turbulence(case: &mut Case, refresh: impl Fn(&mut Continuum, f64, bool) -> bool) {
    if !matches!(case.solver.method, SolverMethod::FvRans { .. }) {
        return;
    }
    let mut changed = false;
    for i in 0..case.setup.physics.0.len() {
        let name = case.setup.physics.0[i].name.clone();
        let (tu, rough) = (case.setup.inflow_intensity(&name), case.setup.rough_walls(&name));
        let c = &mut case.setup.physics.0[i];
        if !c.free_surface() {
            changed |= refresh(c, tu, rough);
        }
    }
    if changed {
        case.sync_solver_from_physics();
    }
}

/// "collision = cumulant (D3Q27) is automatic: …" for the solver's collision model.
pub fn explain_collision(r: &Resolved<Collision>) -> String {
    let v = collision_label(r.value);
    match &r.source {
        Source::User => format!("collision model = {v} was picked by you and is locked; reset it to let FluidCraft choose."),
        Source::Auto { formula, inputs, .. } => {
            let with: Vec<String> = inputs.iter().map(|i| format!("{} = {}", i.name, i.value)).collect();
            let mut s = format!("collision model = {v} is automatic: {formula}");
            if !with.is_empty() {
                s.push_str(&format!(", with {}", with.join(", ")));
            }
            s.push('.');
            s
        }
    }
}

/// The precision FluidCraft picks for a solver, as an explainable value: single for the lattice
/// Boltzmann solver, double for the finite-volume one.
pub fn auto_precision(method: &SolverMethod) -> Resolved<Precision> {
    match method {
        SolverMethod::Lbm { .. } => Resolved::auto(
            Precision::Single,
            "solver.precision.lbm",
            "single precision for the lattice Boltzmann solver: it stores each population as its difference from the rest state, which keeps round-off far below the grid's own error, and 32-bit numbers halve the memory and nearly double the speed",
            vec![],
        ),
        SolverMethod::FvRans { .. } => Resolved::auto(
            Precision::Double,
            "solver.precision.fv",
            "double precision for the finite-volume solver: the pressure correction and small changes of large values need the extra digits to converge tightly",
            vec![],
        ),
        SolverMethod::FvDensity { .. } => Resolved::auto(
            Precision::Double,
            "solver.precision.fv_density",
            "double precision for the density-based solver, the only precision it computes in: small differences of the large total energy carry the pressure",
            vec![],
        ),
    }
}

/// Keep the solver's precision in step with the solver: an automatic value follows the solver
/// (switching from lattice Boltzmann to finite volume switches single to double); a value you
/// picked is locked and stays.
pub fn refresh_precision(case: &mut Case) {
    let auto = auto_precision(&case.solver.method);
    match &mut case.solver.precision {
        Some(r) => {
            r.refresh(auto);
        }
        None => case.solver.precision = Some(auto),
    }
}

/// True when `method` can compute in precision `p` in this version: the finite-volume solver in
/// double precision or in mixed precision (its single: 32-bit linear solves, 64-bit residuals
/// and solution); the lattice Boltzmann solver in single precision, and in double precision on
/// the CPU and on a GPU with 64-bit floats in shaders (most desktop GPUs on Vulkan or DX12; not
/// Apple's Metal). Where a precision is not available a run uses the solver's automatic one and
/// the case shows a warning.
pub fn precision_available(method: &SolverMethod, p: Precision) -> bool {
    precision_available_on(method, p, runs_in_f64())
}

/// True when the GPU this build finds computes in double precision, or there is none: the CPU always does.
pub fn gpu_has_f64() -> bool {
    gpu_info().map(|g| g.f64).unwrap_or(true)
}

/// [`precision_available`] for a GPU that does (`gpu_f64`) or does not offer 64-bit floats.
pub fn precision_available_on(method: &SolverMethod, p: Precision, gpu_f64: bool) -> bool {
    match (method, p) {
        (SolverMethod::Lbm { .. }, Precision::Single) => true,
        (SolverMethod::Lbm { gpu, .. }, Precision::Double) => !gpu || gpu_f64,
        (SolverMethod::FvRans { .. }, _) => true,
        (SolverMethod::FvDensity { .. }, p) => p == Precision::Double,
    }
}

/// "precision = single is automatic: …" for the solver's precision.
pub fn explain_precision(r: &Resolved<Precision>) -> String {
    r.explain("precision")
}

/// What the GPU adapter offers (cached: looking for an adapter takes a moment).
#[derive(Clone, Debug, Serialize)]
pub struct GpuInfo {
    pub name: String,
    pub max_buffer: u64,
    pub software: bool,
    pub integrated: bool,
    /// 64-bit floats in shaders (SHADER_F64): double precision runs on this GPU.
    pub f64: bool,
}

/// The GPU this build would use, or why there is none.
pub fn gpu_info() -> Result<GpuInfo, String> {
    static INFO: OnceLock<Result<GpuInfo, String>> = OnceLock::new();
    INFO.get_or_init(|| {
        #[cfg(feature = "gpu")]
        {
            crate::gpu::probe_adapter().map(|p| GpuInfo { name: p.name, max_buffer: p.max_buffer, software: p.software, integrated: p.integrated, f64: p.f64 })
        }
        #[cfg(not(feature = "gpu"))]
        {
            Err("this build of FluidCraft has no GPU support".to_string())
        }
    })
    .clone()
}

/// The GPU that a lattice run goes to by itself, or why there is none. One that the driver only imitates on the CPU, as on
/// a computer without a graphics card, does not count: the solver for the CPU is faster. `FLUIDCRAFT_SOFTWARE_GPU=1` lets
/// it count, to try the GPU's code on such a computer.
pub fn own_card() -> Result<GpuInfo, String> {
    not_imitated(gpu_info()?, std::env::var_os("FLUIDCRAFT_SOFTWARE_GPU").is_some())
}

fn not_imitated(card: GpuInfo, unless: bool) -> Result<GpuInfo, String> {
    if card.software && !unless {
        return Err(format!("{} is only software, and slower than the CPU itself", card.name));
    }
    Ok(card)
}

/// Whether a lattice run that may go to a GPU is to try one: not where the only one is imitated ([`own_card`]). Where there
/// is none at all the run finds that out for itself, and says so.
pub fn try_card(may: bool) -> bool {
    may && (own_card().is_ok() || gpu_info().is_err())
}

/// True when a lattice run that may go to a GPU can compute in double precision, on the GPU it goes to by itself or, where
/// there is none, on the CPU.
pub fn runs_in_f64() -> bool {
    own_card().map_or(true, |g| g.f64)
}

/// Device class for throughput figures.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum DeviceClass {
    Cpu,
    Gpu,
}

/// What a run's throughput goes by: where it runs, how its fluid collides, and how many things that carries.
type Pace = (DeviceClass, Collision, usize);

fn measured() -> &'static Mutex<HashMap<Pace, f64>> {
    static M: OnceLock<Mutex<HashMap<Pace, f64>>> = OnceLock::new();
    M.get_or_init(Default::default)
}

/// Remember the throughput a run measured (million lattice-cell updates per second) with `things` carried by its fluid (heat,
/// gases and smoke, counted as [`crate::carried::Carries::weighs`] does), so later estimates on this computer use it.
pub fn record_throughput(gpu: bool, collision: Collision, things: usize, mlups: f64) {
    if mlups.is_finite() && mlups > 0.0 {
        let k = (if gpu { DeviceClass::Gpu } else { DeviceClass::Cpu }, collision, things);
        if let Ok(mut m) = measured().lock() {
            m.insert(k, mlups);
        }
    }
}

/// The throughputs measured so far, each as [`record_throughput`] takes it.
pub fn throughputs() -> Vec<(bool, Collision, usize, f64)> {
    let each = |((class, collision, things), mlups): (&Pace, &f64)| (*class == DeviceClass::Gpu, *collision, *things, *mlups);
    measured().lock().map(|m| m.iter().map(each).collect()).unwrap_or_default()
}

/// Throughput, MLUPS, with `things` carried by the fluid, and whether it was measured here.
pub fn throughput(gpu: Option<&GpuInfo>, collision: Collision, things: usize) -> (f64, bool) {
    let class = if gpu.is_some() { DeviceClass::Gpu } else { DeviceClass::Cpu };
    let known = |things| measured().lock().ok().and_then(|m| m.get(&(class, collision, things)).copied());
    if let Some(v) = known(things) {
        return (v, true);
    }
    // (what a flow without them was measured to take, and the rest by rule)
    let longer = crate::carried::longer(things, gpu.is_some());
    if let Some(v) = known(0) {
        return (v / longer, true);
    }
    // rough figures: TRT D3Q19 on one modern core ≈ 6.5 MLUPS (the default sphere on 4 cores
    // gave 26 MLUPS); cumulant D3Q27 does about half the work rate
    let factor = match collision {
        Collision::Trt => 1.0,
        Collision::Cumulant => 0.5,
    };
    let base = match gpu {
        None => {
            // the solver's threads (the rayon pool, RAYON_NUM_THREADS when set), not the computer's
            let threads = rayon::current_num_threads() as f64;
            6.5 * threads.powf(0.9)
        }
        Some(g) if g.software => 12.0,
        Some(g) if g.integrated => 120.0,
        Some(_) => 1500.0,
    };
    (base * factor / longer, false)
}

/// Why the GPU is or is not used.
#[derive(Clone, Debug, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum GpuFit {
    /// The case asks for the CPU.
    NotAsked,
    Fits {
        name: String,
    },
    /// The grid needs more GPU memory than the adapter allows; `max_cells` across the part
    /// would fit.
    TooBig {
        name: String,
        need_mb: u64,
        allow_mb: u64,
        max_cells: usize,
    },
    /// No usable adapter.
    NoGpu {
        reason: String,
    },
}

impl GpuFit {
    pub fn on_gpu(&self) -> bool {
        matches!(self, GpuFit::Fits { .. })
    }

    /// One sentence for a user, or `None` when everything is as asked.
    pub fn problem(&self) -> Option<String> {
        match self {
            GpuFit::TooBig { need_mb, allow_mb, max_cells, .. } => Some(format!(
                "This grid does not fit the GPU ({need_mb} MB needed, the GPU allows {allow_mb} MB), so it runs on the CPU. Up to {max_cells} cells across the part fit the GPU."
            )),
            GpuFit::NoGpu { reason } => Some(format!("No usable GPU ({reason}), so it runs on the CPU.")),
            _ => None,
        }
    }
}

/// What a run of a wind-tunnel case will cost.
#[derive(Clone, Debug, Serialize)]
pub struct Estimate {
    pub level: Option<Level>,
    pub cells_across: usize,
    /// The cells along each axis, on the coarsest level, and how large they are, m.
    pub dims: [usize; 3],
    pub cell: f64,
    /// Levels of cells inside each other: 1 without refinement.
    pub levels: usize,
    /// The cells of all levels.
    pub cells: usize,
    /// Solver memory, bytes.
    pub memory: u64,
    pub gpu: GpuFit,
    /// The device the run will use, e.g. "GPU: …" or "CPU: 8 threads".
    pub device: String,
    pub mlups: f64,
    /// The throughput was measured by an earlier run on this computer.
    pub measured: bool,
    /// Steps of one flow-through, on the coarsest level: each finer one takes twice as many.
    pub steps_per_pass: usize,
    /// Steps to the step limit of the stopping criteria (`None`: runs until stopped).
    pub steps: Option<usize>,
    /// Seconds for one flow-through.
    pub seconds_per_pass: f64,
    /// Seconds to the step limit, including the initialising run when there is one.
    pub seconds: Option<f64>,
    pub reynolds: f64,
    /// The grid is too coarse for the Reynolds number: the turbulence model (LES) is
    /// switched on and the result is indicative.
    pub under_resolved: bool,
    /// The walls take the friction of the law of the wall then.
    pub wall_law: bool,
}

impl Estimate {
    /// The turbulence model that a grid too coarse for the flow switches on.
    pub fn turbulence_model(&self) -> &'static str {
        if self.wall_law {
            "a turbulence model (LES) with the law of the wall"
        } else {
            "a turbulence model (LES)"
        }
    }

    /// "about 3 min on the GPU".
    pub fn time_text(&self) -> String {
        let where_ = if self.gpu.on_gpu() { "GPU" } else { "CPU" };
        match self.seconds {
            Some(s) => format!("about {} on the {where_}", duration(s)),
            None => format!("{} per flow-through on the {where_}", duration(self.seconds_per_pass)),
        }
    }
}

/// "45 s", "4 min", "2.5 h".
pub fn duration(s: f64) -> String {
    if s < 90.0 {
        format!("{:.0} s", s.max(1.0))
    } else if s < 5400.0 {
        format!("{:.0} min", s / 60.0)
    } else if s < 48.0 * 3600.0 {
        format!("{:.1} h", s / 3600.0)
    } else {
        format!("{:.1} days", s / 86400.0)
    }
}

/// Estimate a run of `o` with these stopping criteria around a part of `size` (metres),
/// on the GPU when `want_gpu` and the computer has one of its own.
pub fn estimate(o: &TunnelOpts, stopping: &crate::case::ObjectList<StopCriterion>, size: [f64; 3], want_gpu: bool) -> Estimate {
    estimate_with(o, stopping, size, want_gpu.then(own_card))
}

/// [`estimate`] with the GPU given (`None`: the case asks for the CPU), for tests.
pub fn estimate_with(o: &TunnelOpts, stopping: &crate::case::ObjectList<StopCriterion>, size: [f64; 3], gpu: Option<Result<GpuInfo, String>>) -> Estimate {
    let grids = grids_of(size, o);
    let (dims, dx) = (grids[0].dims(), grids[0].dx);
    // (a finer level is worked through more often)
    let (cells, updates) = level_cells(&grids);
    let memory = memory_of(cells, o);
    let q: u64 = match o.collision {
        Collision::Trt => 19,
        Collision::Cumulant => 27,
    } * match o.precision {
        Precision::Single => 1,
        Precision::Double => 2,
    };
    let fit = match &gpu {
        None => GpuFit::NotAsked,
        Some(Err(e)) => GpuFit::NoGpu { reason: e.clone() },
        Some(Ok(g)) => {
            // each level has memory of its own on the card
            let need_of = |grids: &[Grid]| grids.iter().map(|g| g.n() as u64).max().unwrap_or(0).saturating_mul(4 * q);
            let need = need_of(&grids);
            if need > g.max_buffer {
                let max_cells = most_across(o.cells, |n| need_of(&grids_of(size, &TunnelOpts { cells: n, ..o.clone() })) <= g.max_buffer).max(4);
                GpuFit::TooBig { name: g.name.clone(), need_mb: need >> 20, allow_mb: g.max_buffer >> 20, max_cells }
            } else {
                GpuFit::Fits { name: g.name.clone() }
            }
        }
    };
    let gpu_used = match (&gpu, &fit) {
        (Some(Ok(g)), GpuFit::Fits { .. }) => Some(g),
        _ => None,
    };
    let (mlups, measured) = throughput(gpu_used, o.collision, o.carries.weighs());
    let device = match gpu_used {
        Some(g) => format!("GPU: {}", g.name),
        None => format!("CPU: {} threads", rayon::current_num_threads()),
    };
    let speed = o.speed.max(1e-12);
    let u_lat = lattice_speed(o, size);
    let dt = dx * u_lat / speed;
    let pass = dims[0] as f64 * dx / speed;
    let steps_per_pass = (pass / dt).ceil() as usize;
    let steps = step_limit(stopping, dt, pass);
    let rate = mlups * 1e6;
    let seconds_per_pass = updates as f64 * steps_per_pass as f64 / rate;
    let mut seconds = steps.map(|n| updates as f64 * n as f64 / rate);
    if let (Some(s), Some(p)) = (seconds.as_mut(), o.precursor().filter(|_| o.init.mode == InitMode::Precursor)) {
        let before = grids_of(size, &p);
        // (it carries nothing)
        let (pm, _) = throughput(gpu_used, p.collision, 0);
        *s += level_cells(&before).1 as f64 * (before[0].nx as f64 / u_lat) * p.flow_throughs / (pm * 1e6);
    }
    let l = size[1].max(size[2]);
    let reynolds = o.speed * l / o.nu;
    let tau = 3.0 * u_lat * o.cells as f64 / reynolds + 0.5;
    Estimate {
        level: Level::of(o.cells, flow_throughs_of(stopping)),
        cells_across: o.cells,
        dims,
        cell: dx,
        levels: grids.len(),
        cells,
        memory,
        gpu: fit,
        device,
        mlups,
        measured,
        steps_per_pass,
        steps,
        seconds_per_pass,
        seconds,
        reynolds,
        under_resolved: crate::tunnel::takes_les(tau),
        wall_law: crate::tunnel::takes_law(o.wall_treatment, tau, reynolds),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::case::{ObjectList, StopCriterion, StopKind};

    fn stops(passes: f64) -> ObjectList<StopCriterion> {
        [StopCriterion::new(StopKind::FlowThroughs { passes })].into_iter().collect()
    }

    #[test]
    fn levels_round_trip() {
        for l in Level::ALL {
            assert_eq!(Level::of(l.cells(), Some(l.flow_throughs())), Some(l));
        }
        assert_eq!(Level::of(20, None), None);
        assert_eq!(Level::of(32, Some(5.0)), None);
    }

    #[test]
    fn draft_is_much_cheaper_than_standard() {
        let size = [1.0; 3];
        let mut o = TunnelOpts { cells: Level::Draft.cells(), ..Default::default() };
        let d = estimate_with(&o, &stops(2.0), size, None);
        o.cells = Level::Standard.cells();
        let s = estimate_with(&o, &stops(3.0), size, None);
        assert_eq!(d.level, Some(Level::Draft));
        assert_eq!(s.level, Some(Level::Standard));
        // work goes with cells⁴ × flow-throughs: about 24 times
        let r = s.seconds.unwrap() / d.seconds.unwrap();
        assert!(r > 15.0 && r < 35.0, "{r}");
        assert!(d.under_resolved, "the default sphere at 10 m/s is under-resolved");
    }

    /// Finer boxes round the part cost what their cells do, and not what the whole tunnel on the finest of them would.
    #[test]
    fn finer_boxes_cost_what_their_cells_do() {
        let size = [1.0; 3];
        let one = TunnelOpts { cells: 32, ..Default::default() };
        let refinement = crate::tunnel::RefineOpts { mode: crate::tunnel::RefineMode::Fixed, levels: 2, ..Default::default() };
        let boxes = TunnelOpts { refinement, ..one.clone() };
        let g = GpuInfo { name: "test".into(), max_buffer: 128 << 20, software: false, integrated: false, f64: true };
        let [a, b] = [&one, &boxes].map(|o| estimate_with(o, &stops(3.0), size, Some(Ok(g.clone()))));
        assert_eq!((a.levels, b.levels), (1, 3));
        let grids = crate::tunnel::level_grids(size, &boxes).unwrap();
        let (cells, updates) = level_cells(&grids);
        assert_eq!((b.cells, b.dims), (cells, grids[0].dims()));
        assert!(b.cells < a.cells / 3 && b.memory < a.memory / 3, "{} of {}", b.cells, a.cells);
        // the steps are those of the largest cells: in one of them the wind goes as many cells ahead on both grids
        assert_eq!(b.steps.unwrap() * a.dims[0], a.steps.unwrap() * b.dims[0]);
        assert!((b.seconds.unwrap() - updates as f64 * b.steps.unwrap() as f64 / (b.mlups * 1e6)).abs() < 1e-6);
        // the card takes one level at a time
        assert!(!a.gpu.on_gpu() && b.gpu.on_gpu());
    }

    #[test]
    fn gpu_too_small_falls_back_with_a_size_that_fits() {
        let o = TunnelOpts { cells: 32, ..Default::default() };
        let g = GpuInfo { name: "test".into(), max_buffer: 128 << 20, software: false, integrated: false, f64: true };
        let e = estimate_with(&o, &stops(3.0), [1.0; 3], Some(Ok(g.clone())));
        let GpuFit::TooBig { max_cells, need_mb, .. } = e.gpu.clone() else { panic!("{:?}", e.gpu) };
        assert!(need_mb > 128);
        assert!(!e.gpu.on_gpu() && e.device.starts_with("CPU"));
        assert!(e.gpu.problem().unwrap().contains("does not fit"));
        let o2 = TunnelOpts { cells: max_cells, ..o };
        assert!(estimate_with(&o2, &stops(3.0), [1.0; 3], Some(Ok(g.clone()))).gpu.on_gpu());
        let o3 = TunnelOpts { cells: max_cells + 1, ..o2 };
        assert!(!estimate_with(&o3, &stops(3.0), [1.0; 3], Some(Ok(g))).gpu.on_gpu());
    }

    #[test]
    fn measured_throughput_replaces_the_model() {
        let o = TunnelOpts { cells: 8, collision: Collision::Cumulant, ..Default::default() };
        record_throughput(false, Collision::Cumulant, 0, 1.0);
        let e = estimate_with(&o, &stops(1.0), [1.0; 3], None);
        assert!(e.measured);
        assert_eq!(e.mlups, 1.0);
        assert!((e.seconds.unwrap() - e.cells as f64 * e.steps.unwrap() as f64 / 1e6).abs() < 1e-6);
        // what the fluid carries takes its time beside that, by rule until a run with as much of it was measured
        let is = crate::carried::Is::Scalar { name: "Smoke".into(), unit: "-".into() };
        let smoke = crate::carried::Thing { is, diffusivity: 1e-5, schmidt: 0.7, start: 0.0, lift: [0.0; 3], level: 0.0, lighter: 0.0, range: [0.0, 1.0] };
        let with = |n: usize| {
            let o = TunnelOpts { carries: crate::carried::Carries { things: vec![smoke.clone(); n], ..Default::default() }, ..o.clone() };
            estimate_with(&o, &stops(1.0), [1.0; 3], None).seconds.unwrap() / e.seconds.unwrap()
        };
        assert!(with(1) > 2.0 && with(2) > with(1), "{} {}", with(1), with(2));
        // (a gas that is as quick as it is light takes about as long as two more)
        let light = crate::carried::Carries { things: vec![crate::carried::Thing { lighter: 0.5, ..smoke.clone() }], ..Default::default() };
        assert_eq!((light.weighs(), crate::carried::Carries { things: vec![smoke.clone()], ..Default::default() }.weighs()), (3, 1));
        record_throughput(false, Collision::Cumulant, 2, 0.1);
        assert!((with(2) - 10.0).abs() < 1e-6 && with(1) < 10.0);
    }

    #[test]
    fn set_level_changes_grid_and_run_length() {
        let mut c = Case::default();
        set_level(&mut c, Level::Draft).unwrap();
        assert_eq!(c.lattice_cells(), Some(16));
        assert_eq!(c.tunnel_opts().flow_throughs, 2.0);
        assert_eq!(Level::of(c.tunnel_opts().cells, flow_throughs_of(&c.stopping)), Some(Level::Draft));
        let n = c.stopping.len();
        set_level(&mut c, Level::Final).unwrap();
        assert_eq!(c.stopping.len(), n, "the existing criterion is changed, not a new one added");
        assert_eq!(c.tunnel_opts().cells, 48);
    }

    #[test]
    fn a_level_sizes_the_automated_mesh_and_says_when_a_steady_run_has_settled() {
        let mut c = Case::starting(TunnelOpts::default());
        assert!(takes_level(&c));
        assert_eq!(level_of(&c), Some(Level::Standard), "an automatic mesh is Standard until you pick");
        let within = |c: &Case| {
            c.stopping
                .iter()
                .filter_map(|x| if let StopKind::Asymptotic { report, tolerance, .. } = &x.kind { Some((report.clone(), *tolerance)) } else { None })
                .collect::<Vec<_>>()
        };
        assert!(within(&c).is_empty());
        let (lattice, n) = (c.meshes.by_name("Lattice").cloned(), c.stopping.len());
        let said = set_level(&mut c, Level::Draft).unwrap();
        assert!(said.contains("twice the Standard size") && said.contains("within 1 %") && said.contains("at the latest after 500 iterations"), "{said}");
        assert_eq!((level_of(&c), within(&c)), (Some(Level::Draft), vec![("Drag coefficient".to_string(), 0.01)]));
        assert_eq!((c.stopping.len(), step_limit(&c.stopping, 1.0, 1e9)), (n + 1, Some(500)));
        // the same criteria follow the next pick, and the lattice, which the run does not use, stays
        set_level(&mut c, Level::Final).unwrap();
        assert_eq!((level_of(&c), within(&c), c.stopping.len()), (Some(Level::Final), vec![("Drag coefficient".to_string(), 0.002)], n + 1));
        assert_eq!(step_limit(&c.stopping, 1.0, 1e9), Some(STEADY_ITERATION_CAP));
        assert_eq!(c.meshes.by_name("Lattice").cloned(), lattice);
        // a base size of your own is no level, until you pick one
        let own = |c: &mut Case| {
            let mesh = c.solver.mesh.clone();
            let i = c.meshes.find(&mesh).unwrap();
            let MeshKind::Polyhedral { source: PolySource::Automated { base_size, .. } } = &mut c.meshes.get_mut(i).unwrap().kind else { panic!("an automated mesh") };
            *base_size = 0.2;
        };
        own(&mut c);
        assert_eq!(level_of(&c), None);
        set_level(&mut c, Level::Standard).unwrap();
        assert_eq!(level_of(&c), Some(Level::Standard));
        // a run in time lasts the level's flow-throughs, and does not watch the drag
        let mut t = Case::starting(TunnelOpts::default());
        t.apply(crate::case::Edit::SetSolver { method: SolverMethod::FvRans { time: crate::case::TimeScheme::Transient, turbulence: Default::default() } }).unwrap();
        let said = set_level(&mut t, Level::Final).unwrap();
        assert!(said.contains("4 flow-throughs") && within(&t).is_empty(), "{said}");
        assert_eq!(flow_throughs_of(&t.stopping), Some(4.0));
    }

    #[test]
    fn a_cell_size_of_your_own_is_no_fidelity_and_picking_one_hands_it_back() {
        use fluidcraft_case::params::Binding;
        type Size = fn(&mut fluidcraft_case::setup::AutoMeshControls) -> &mut Option<MeshLength>;
        let node = |c: &Case| format!("meshes/{}", c.solver.mesh);
        let controls = |c: &mut Case, f: &mut dyn FnMut(&mut fluidcraft_case::setup::AutoMeshControls)| {
            let i = c.meshes.find(&c.solver.mesh.clone()).unwrap();
            let MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } = &mut c.meshes.get_mut(i).unwrap().kind else { panic!("an automated mesh") };
            f(controls);
        };
        let sizes: [(&str, &str, Size); 3] = [
            ("surface cell size", "surface_size", |c| &mut c.surface_size),
            ("wake cell size", "wake_size", |c| &mut c.wake_size),
            ("minimum surface size", "min_surface_size", |c| &mut c.min_surface_size),
        ];
        for (name, field, size) in sizes {
            let mut c = Case::starting(TunnelOpts::default());
            controls(&mut c, &mut |a| *size(a) = Some(MeshLength::Metres(0.002)));
            // (with the same cells on the walls at every fidelity, the one it has would be a name only)
            assert_eq!((level_of(&c), mesh_level(&c)), (None, Some(Level::Standard)), "{name}");
            assert_eq!(own_surface_size(&c), (field == "surface_size").then_some(0.002));
            c.bindings.push(Binding { node: node(&c), field: format!("controls.{field}.metres"), expression: "4 mm / 2".into() });
            let said = set_level(&mut c, Level::Draft).unwrap();
            assert!(said.ends_with(&format!("What was set by hand is automatic again: {name} 2 mm (= 4 mm / 2)")), "{said}");
            assert_eq!(level_of(&c), Some(Level::Draft), "{name}");
            controls(&mut c, &mut |a| assert_eq!(*size(a), None, "{name}"));
            assert!(c.bindings.is_empty());
            // a share of the base size goes along with it
            controls(&mut c, &mut |a| *size(a) = Some(MeshLength::PercentOfBase(5.0)));
            assert_eq!(level_of(&c), Some(Level::Draft), "{name}");
            let said = set_level(&mut c, Level::Final).unwrap();
            assert!(!said.contains("by hand"), "{said}");
            controls(&mut c, &mut |a| assert_eq!(*size(a), Some(MeshLength::PercentOfBase(5.0)), "{name}"));
            // two cases that are compared keep theirs
            controls(&mut c, &mut |a| *size(a) = Some(MeshLength::Metres(0.002)));
            size_for(&mut c, Level::Standard).unwrap();
            assert_eq!(mesh_level(&c), Some(Level::Standard));
            controls(&mut c, &mut |a| assert_eq!(*size(a), Some(MeshLength::Metres(0.002)), "{name}"));
        }
    }

    #[test]
    fn a_level_sets_the_step_limit_that_ends_the_run() {
        let limit = |steps, enabled| StopCriterion { name: format!("{steps} at most"), enabled, ..StopCriterion::new(StopKind::Steps { steps }) };
        let of = |c: &Case| c.stopping.iter().filter_map(step_limit_alone).collect::<Vec<_>>();
        // beside the usual limit, as a case of the start page had: the run ended at 400, whatever was picked and said
        let mut c = Case::starting(TunnelOpts::default());
        c.stopping.add(limit(400, true));
        assert_eq!(of(&c), [STEADY_ITERATION_CAP, 400]);
        assert!(steady_length(&c).unwrap().ends_with("after 400 iterations"));
        for (level, steps) in [(Level::Final, STEADY_ITERATION_CAP), (Level::Draft, 500), (Level::Standard, STEADY_ITERATION_CAP)] {
            let said = set_level(&mut c, level).unwrap();
            assert!(said.contains(&format!("at the latest after {steps} iterations")), "{said}");
            assert_eq!(step_limit(&c.stopping, 1.0, 1e9), Some(steps), "{:?}", of(&c));
        }
        // of two that are lower, neither ends it sooner; one that is off keeps its number
        let mut c = Case::starting(TunnelOpts::default());
        c.stopping.0.retain(|s| step_limit_alone(s).is_none());
        for l in [limit(300, true), limit(100, false), limit(800, true)] {
            c.stopping.add(l);
        }
        set_level(&mut c, Level::Final).unwrap();
        assert_eq!(of(&c), [STEADY_ITERATION_CAP, 100, STEADY_ITERATION_CAP]);
    }

    #[test]
    fn a_run_in_time_drops_what_a_level_gave_a_steady_one_and_back() {
        use crate::case::{Edit, TimeScheme};
        let volume = |time| Edit::SetSolver { method: SolverMethod::FvRans { time, turbulence: Default::default() } };
        let names = |c: &Case| c.stopping.iter().map(|s| s.name.clone()).collect::<Vec<_>>();
        let mut c = Case::starting(TunnelOpts::default());
        set_level(&mut c, Level::Draft).unwrap();
        let steady = names(&c);
        assert!(steady.contains(&"Drag coefficient converged".to_string()) && steady.contains(&"Maximum steps".to_string()), "{steady:?}");
        // 500 time steps, or a drag that varies little over 100 of them, would end a run in time long before it is done
        c.apply(volume(TimeScheme::Transient)).unwrap();
        let time = names(&c);
        assert!(!time.contains(&"Drag coefficient converged".to_string()) && !time.contains(&"Maximum steps".to_string()), "{time:?}");
        assert_eq!((level_of(&c), flow_throughs_of(&c.stopping)), (Some(Level::Draft), Some(2.0)));
        c.apply(volume(TimeScheme::Steady)).unwrap();
        let mut again = names(&c);
        again.sort();
        let mut before = steady;
        before.sort();
        assert_eq!((again, step_limit(&c.stopping, 1.0, 1e9)), (before, Some(500)));
        // what you set yourself stays, both ways
        let own = |c: &mut Case, k: StopKind| c.stopping.0.iter_mut().find(|s| std::mem::discriminant(&s.kind) == std::mem::discriminant(&k)).unwrap().kind = k.clone();
        own(&mut c, StopKind::Steps { steps: 800 });
        own(&mut c, StopKind::FlowThroughs { passes: 5.0 });
        c.apply(volume(TimeScheme::Transient)).unwrap();
        assert!(names(&c).contains(&"Maximum steps".to_string()));
        assert_eq!(flow_throughs_of(&c.stopping), Some(5.0));
    }

    #[test]
    fn a_drafts_limits_go_with_the_steady_run_when_the_mesh_has_a_size_of_its_own_since() {
        use crate::case::{Edit, TimeScheme};
        let mut draft = Case::starting(TunnelOpts::default());
        set_level(&mut draft, Level::Draft).unwrap();
        let mesh = draft.solver.mesh.clone();
        let i = draft.meshes.find(&mesh).unwrap();
        if let MeshKind::Polyhedral { source: PolySource::Automated { base_size, .. } } = &mut draft.meshes.get_mut(i).unwrap().kind {
            *base_size = 0.1;
        }
        assert_eq!(level_of(&draft), None, "Custom");
        let left = |c: &Case| c.stopping.iter().filter(|s| matches!(s.kind, StopKind::Steps { .. } | StopKind::Asymptotic { .. })).map(|s| s.name.clone()).collect::<Vec<_>>();
        assert_eq!(left(&draft).len(), 2);
        // to a run in time, by the physics as by the solver
        let mut c = draft.clone();
        c.setup.physics.0[0].time = fluidcraft_case::setup::Time::Transient;
        c.sync_solver_from_physics();
        assert_eq!((c.solver.method.run_kind(), left(&c)), (RunKind::Transient, vec![]));
        let mut c = draft.clone();
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: Default::default() } }).unwrap();
        assert_eq!(left(&c), Vec::<String>::new());
        // and to a lattice with cells of its own
        let mut c = draft.clone();
        c.meshes.add(crate::case::MeshSpec::new("Lattice", MeshKind::Lattice { cells: 20 }));
        for m in c.meshes.0.iter_mut() {
            if let MeshKind::Lattice { cells } = &mut m.kind {
                *cells = 20;
            }
        }
        c.apply(Edit::SetSolver { method: SolverMethod::Lbm { collision: Collision::Trt, gpu: false } }).unwrap();
        assert_eq!((c.lattice_cells(), left(&c)), (Some(20), vec![]));
        // a criterion you added yourself is not one the Draft gave
        let mut c = draft;
        c.stopping.add(StopCriterion::new(converged_default("Lift force", RunKind::Steady, None)));
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: Default::default() } }).unwrap();
        assert_eq!(left(&c), ["Lift force converged"]);
    }

    #[test]
    fn a_criterion_switched_off_stays_off_at_every_level() {
        let mut c = Case::starting(TunnelOpts::default());
        set_level(&mut c, Level::Draft).unwrap();
        for s in c.stopping.0.iter_mut() {
            s.enabled = false;
        }
        let said = set_level(&mut c, Level::Final).unwrap();
        assert!(c.stopping.iter().all(|s| !s.enabled), "{:?}", c.stopping);
        assert!(!said.contains("stops"), "{said}");
    }

    #[test]
    fn the_fidelity_comes_along_when_the_solver_changes() {
        use crate::case::Edit;
        let lattice = SolverMethod::Lbm { collision: Collision::Trt, gpu: false };
        let volume = SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        let mut c = Case::starting(TunnelOpts::default());
        set_level(&mut c, Level::Draft).unwrap();
        c.apply(Edit::SetSolver { method: lattice.clone() }).unwrap();
        assert_eq!((level_of(&c), c.lattice_cells()), (Some(Level::Draft), Some(16)));
        set_level(&mut c, Level::Final).unwrap();
        c.apply(Edit::SetSolver { method: volume.clone() }).unwrap();
        assert_eq!(level_of(&c), Some(Level::Final));
        // a grid of your own stays yours, on either side
        c.apply(Edit::SetSolver { method: lattice.clone() }).unwrap();
        let i = c.meshes.find("Lattice").unwrap();
        c.meshes.get_mut(i).unwrap().kind = MeshKind::Lattice { cells: 20 };
        c.apply(Edit::SetSolver { method: volume }).unwrap();
        assert_eq!(level_of(&c), Some(Level::Final), "no level to bring: the mesh keeps the one it had");
        set_level(&mut c, Level::Draft).unwrap();
        c.apply(Edit::SetSolver { method: lattice }).unwrap();
        assert_eq!(c.lattice_cells(), Some(20));
    }

    #[test]
    fn the_fidelity_comes_along_from_a_run_in_time_too() {
        use crate::case::{Edit, TimeScheme};
        let to = |method: SolverMethod| Edit::SetSolver { method };
        let lattice = SolverMethod::Lbm { collision: Collision::Trt, gpu: false };
        let in_time = SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: Default::default() };
        // the run in time has the flow-throughs of the level already, the lattice still its first cells
        for l in Level::ALL {
            let mut c = Case::starting(TunnelOpts::default());
            set_level(&mut c, l).unwrap();
            c.apply(to(in_time.clone())).unwrap();
            assert_eq!(flow_throughs_of(&c.stopping), Some(l.flow_throughs()), "{l:?}");
            c.apply(to(lattice.clone())).unwrap();
            assert_eq!((level_of(&c), c.lattice_cells()), (Some(l), Some(l.cells())), "{l:?}");
        }
        // a run length of your own stays yours, with the cells it had
        let mut c = Case::starting(TunnelOpts::default());
        set_level(&mut c, Level::Final).unwrap();
        c.apply(to(in_time)).unwrap();
        run_for(&mut c, 5.0);
        c.apply(to(lattice)).unwrap();
        assert_eq!((level_of(&c), c.lattice_cells(), flow_throughs_of(&c.stopping)), (None, Some(32), Some(5.0)));
    }

    #[test]
    fn a_mesh_with_given_cells_has_no_level() {
        let mut c = Case::starting(TunnelOpts::default());
        let mesh = c.solver.mesh.clone();
        let i = c.meshes.find(&mesh).unwrap();
        c.meshes.get_mut(i).unwrap().kind = MeshKind::Polyhedral { source: PolySource::Block { cells: [8, 8, 8] } };
        let before = c.clone();
        assert!(!takes_level(&c) && level_of(&c).is_none());
        let e = set_level(&mut c, Level::Draft).unwrap_err();
        assert!(e.contains(&mesh) && e.contains("solver.use_mesh"), "{e}");
        assert_eq!(c, before);
    }

    #[test]
    fn collision_follows_reynolds_until_picked() {
        let mut c = Case::default();
        refresh_collision(&mut c, Some([1.0; 3]));
        assert_eq!(c.tunnel_opts().collision, Collision::Cumulant, "Re 6.7e5: cumulant");
        let r = c.solver.collision_choice.clone().unwrap();
        assert!(r.is_auto() && explain_collision(&r).contains("automatic"));
        // slow, small: laminar, TRT
        c.tunnel.speed = 0.01;
        refresh_collision(&mut c, Some([0.1; 3]));
        assert_eq!(c.tunnel_opts().collision, Collision::Trt);
        // the user picks cumulant: locked, no longer follows
        c.solver.method = SolverMethod::Lbm { collision: Collision::Cumulant, gpu: true };
        refresh_collision(&mut c, Some([0.1; 3]));
        let r = c.solver.collision_choice.clone().unwrap();
        assert!(r.locked && !r.is_auto());
        assert_eq!(c.tunnel_opts().collision, Collision::Cumulant);
        // reset: follows the Reynolds number again
        c.solver.collision_choice.as_mut().unwrap().locked = false;
        refresh_collision(&mut c, Some([0.1; 3]));
        assert_eq!(c.tunnel_opts().collision, Collision::Trt);
    }

    /// The gas over a fire goes fast also where the wind hardly blows.
    #[test]
    fn collision_follows_the_gas_over_a_fire() {
        use fluidcraft_case::fire::{Fire, FireShape, HrrCurve};
        let mut c = Case::default();
        c.tunnel.speed = 0.05;
        let chosen = |c: &mut Case| {
            refresh_collision(c, Some([0.3; 3]));
            (c.tunnel_opts().collision, explain_collision(c.solver.collision_choice.as_ref().unwrap()))
        };
        let (alone, why) = chosen(&mut c);
        assert!(alone == Collision::Trt && !why.contains("fire"), "{why}");
        let name = c.setup.physics.0[0].name.clone();
        let mut burns = |power: f64| {
            let shape = FireShape::Box { min: [0.0; 3], max: [0.3; 3] };
            c.setup.apply(fluidcraft_case::setup::SetupEdit::SetFire { physics: name.clone(), fire: Fire::new("Burner", shape, HrrCurve::Constant { hrr: power }) }).unwrap();
            chosen(&mut c)
        };
        // 57.5 kW has a D* of 0.31 m: 1.7 m/s over that length
        let (over, why) = burns(57.5e3);
        assert!(over == Collision::Cumulant && why.contains("over the fire"), "{why}");
        assert_eq!(burns(10.0).0, Collision::Trt);
    }

    #[test]
    fn old_files_keep_a_picked_cumulant() {
        let mut c = Case::default();
        c.solver.method = SolverMethod::Lbm { collision: Collision::Cumulant, gpu: true };
        c.solver.collision_choice = None;
        c.tunnel.speed = 0.01;
        refresh_collision(&mut c, Some([0.1; 3]));
        assert_eq!(c.tunnel_opts().collision, Collision::Cumulant);
        assert!(c.solver.collision_choice.unwrap().locked);
    }

    #[test]
    fn precision_follows_the_solver_until_picked() {
        let mut c = Case::default();
        c.solver.precision = None;
        assert_eq!(c.solver.precision(), Precision::Single, "no choice yet: automatic for the lattice Boltzmann solver");
        refresh_precision(&mut c);
        let r = c.solver.precision.clone().unwrap();
        assert!(r.is_auto() && explain_precision(&r).contains("automatic"));
        // switching to the finite-volume solver switches the automatic value
        c.solver.method = SolverMethod::FvRans { time: crate::case::TimeScheme::Steady, turbulence: crate::case::RansModel::KOmegaSst };
        refresh_precision(&mut c);
        assert_eq!(c.solver.precision(), Precision::Double);
        assert!(precision_available(&c.solver.method, Precision::Double));
        // the finite-volume solver's single precision is mixed precision, and it runs
        assert!(precision_available(&c.solver.method, Precision::Single));
        assert_eq!(Precision::Single.label(&c.solver.method), "mixed (32-bit solves)");
        // double precision for the lattice Boltzmann solver on the GPU needs 64-bit floats there
        assert!(!precision_available_on(&SolverMethod::Lbm { collision: Collision::Trt, gpu: true }, Precision::Double, false));
        // a picked value is locked and survives a switch back
        c.solver.precision.as_mut().unwrap().set(Precision::Single);
        c.solver.method = SolverMethod::Lbm { collision: Collision::Trt, gpu: true };
        refresh_precision(&mut c);
        assert_eq!(c.solver.precision(), Precision::Single);
        assert!(c.solver.precision.as_ref().unwrap().locked);
        // reset: automatic again
        c.solver.precision.as_mut().unwrap().reset_to_auto();
        c.solver.method = SolverMethod::FvRans { time: crate::case::TimeScheme::Steady, turbulence: crate::case::RansModel::KOmegaSst };
        refresh_precision(&mut c);
        assert_eq!(c.solver.precision(), Precision::Double);
    }

    #[test]
    fn lattice_boltzmann_double_precision_runs_on_the_cpu() {
        let mut c = Case::default();
        c.solver.method = SolverMethod::Lbm { collision: Collision::Trt, gpu: false };
        c.solver.precision = Some(fluidcraft_case::Resolved::user(Precision::Double));
        assert!(precision_available(&c.solver.method, Precision::Double));
        assert_eq!(c.tunnel_opts().precision, Precision::Double);
        assert!(!c.issues().iter().any(|i| i.rule == "solver.precision_unavailable"));
        // twice the bytes for the populations
        let o = c.tunnel_opts();
        assert_eq!(crate::tunnel::bytes_per_cell(o.collision, Precision::Double), 2 * 19 * 8 + 8);
        // on the GPU: double where it has 64-bit floats; elsewhere single, with a warning that
        // offers the CPU
        let gpu = SolverMethod::Lbm { collision: Collision::Trt, gpu: true };
        assert!(precision_available_on(&gpu, Precision::Double, true));
        assert!(!precision_available_on(&gpu, Precision::Double, false));
        c.solver.method = gpu;
        if runs_in_f64() {
            assert_eq!(c.tunnel_opts().precision, Precision::Double);
            assert!(!c.issues().iter().any(|i| i.rule == "solver.precision_unavailable"));
        } else {
            assert_eq!(c.tunnel_opts().precision, Precision::Single);
            let i = c.issues().into_iter().find(|i| i.rule == "solver.precision_unavailable").expect("a warning");
            assert!(i.message.contains("CPU"), "{}", i.message);
            assert_eq!(i.fix.expect("a fix").command, "solver.set", "the fix runs on the CPU");
        }
    }

    /// A computer without a graphics card runs on its CPU, though the driver offers a GPU made of software.
    #[test]
    fn a_gpu_of_software_does_not_count() {
        let card = |software: bool| GpuInfo { name: "Test card".into(), max_buffer: 1 << 30, software, integrated: false, f64: true };
        assert!(not_imitated(card(false), false).is_ok());
        assert!(not_imitated(card(true), true).is_ok(), "asked for, to try the code");
        let o = TunnelOpts { cells: 16, ..Default::default() };
        let e = estimate_with(&o, &stops(2.0), [1.0; 3], Some(not_imitated(card(true), false)));
        assert!(e.device.starts_with("CPU"), "{}", e.device);
        assert_eq!(e.gpu.problem().unwrap(), "No usable GPU (Test card is only software, and slower than the CPU itself), so it runs on the CPU.");
    }

    #[test]
    fn durations_read_well() {
        assert_eq!(duration(30.0), "30 s");
        assert_eq!(duration(240.0), "4 min");
        assert_eq!(duration(3.0 * 3600.0), "3.0 h");
    }
}
