// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs a finite-volume case through the solver contract ([`Solver`] and [`step_coupled`]),
//! with the same events, stopping criteria and result folder as a lattice Boltzmann run.
//!
//! Steady physics: one SIMPLEC iteration per step (`dt` = 1, time counts iterations); the run
//! ends at its stopping criteria (a residual limit and maximum steps unless you changed them),
//! or after [`STEADY_ITERATION_CAP`] iterations when no criterion limits it. Physical-time and
//! flow-through criteria do not apply to it. Transient physics: steps of the physics' time
//! step (fixed or adaptive), each of inner iterations until the criteria "Maximum inner
//! iterations" or "Inner residuals below" end it ([`inner_iterations`]).

use crate::fields::{fields_due, save_post, Sent, Snapshots};
use crate::run::{written, Budget, More, Normaliser, Requests, ResidualRow, RunEvent, RunRequest, StepStatus};
use crate::wind_points::{has_energy, FvWind};
use fluidcraft::case::PolySource;
use fluidcraft::case::{
    applicable, fv_flow_through_time, inner_iterations, limits_run, should_stop, step_limit, Case, Logic, MeshKind, ObjectList, Progress as StopProgress, Report, ReportContext, RunKind, Scene, StopCriterion, StopKind,
    MAX_INNER_ITERATIONS, STEADY_ITERATION_CAP,
};
use fluidcraft::tunnel::Sample;
use fluidcraft_case::boundary_values::BoundaryValues;
use fluidcraft_case::checkpoint::Writer;
use fluidcraft_case::motion::MotionModel;
use fluidcraft_case::results::{FieldSaves, RunWriter, SaveFieldsSettings};
use fluidcraft_case::field::FieldSource;
use fluidcraft_case::setup::{BodyMeshMotion, BodyMotion, BoundaryKind, Continuum, Initial, Region, Setup, TimeStepping, Turbulence, WallTreatment};
use fluidcraft_case::setup::{Phases, Time};
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver, SolverError};
use fluidcraft_case::units::{point, In};
use fluidcraft_fv::cht::case::SolidMeshes;
use fluidcraft_fv::compressible::solver::GasSolver;
use fluidcraft_fv::compressible::FluxScheme;
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::memory::{size, Fit, Left};
use fluidcraft_motion::setup::{start_pose, StartPose};
use fluidcraft_motion::{v3, CouplingSettings, Dofs, HullSurface, Kinematics, Mat3, SixDof};
use std::sync::mpsc::{Receiver, TryRecvError};
use std::sync::Arc;
use std::time::Instant;

/// What a finite-volume run needs (the case as it was when the run started).
#[derive(Clone)]
pub struct FvJob {
    pub case: Case,
    /// Bounding box of the part in metres, for a block mesh around it.
    pub part_box: Option<([f64; 3], [f64; 3])>,
}

/// What went wrong in a solver, the place in space and in the case, and what helps.
fn explain(e: SolverError) -> String {
    let mut m = e.message;
    if let Some(p) = e.position {
        m.push_str(&format!(" at {}", point(p, "m", |v| format!("{v:.3}"))));
    }
    if let Some(n) = e.node {
        m.push_str(&format!(" (at {})", n.0));
    }
    if let Some(h) = e.hint {
        m.push_str(&format!(". {h}"));
    }
    m
}

pub(crate) fn context(case: &Case, part_box: Option<([f64; 3], [f64; 3])>) -> ReportContext {
    let setup = &case.setup;
    let region = setup.regions.get(0);
    let rho = region
        .and_then(|r| setup.physics.by_name(&r.physics))
        .and_then(|p| match &p.phases {
            Phases::Single { material } => setup.material(material),
            Phases::FreeSurface { liquid, .. } => setup.material(liquid),
        })
        .map(|m| m.density)
        .unwrap_or(case.tunnel.rho);
    let speed = case.inflow_speed().unwrap_or(case.tunnel.speed);
    // a compressible region's coefficients take the free stream's density
    let rho = region.and_then(|r| setup.free_stream(r)).map_or(rho, |f| f.density);
    // the part's frontal area along X and reference length, the rule every solver's coefficients
    // follow (fluidcraft::reference); 1 m² and 1 m without a part (a mesh file)
    let part = part_box.and_then(|_| part_reference(case));
    let frontal_area = part.map(|p| p.frontal_area).or(part_box.map(|(lo, hi)| (hi[1] - lo[1]) * (hi[2] - lo[2]))).filter(|a| *a > 0.0).unwrap_or(1.0);
    let length = part_box.map(|(lo, hi)| fluidcraft::reference::reference_length(lo, hi)).filter(|l| *l > 0.0).unwrap_or(1.0);
    // a 2D case: the reference length is the body's chord, the reference area chord × thickness,
    // so that its coefficients are those of the section (the same for any thickness)
    let ctx = match case.section() {
        Some((chord, thickness)) => ReportContext::new(rho, speed, chord * thickness, chord).of_section(true),
        None => ReportContext::new(rho, speed, frontal_area, length),
    };
    ctx.starting_at(case.start_temperature())
}

/// The reference values of the case's part, read as the solvers read it (None when it cannot be).
pub(crate) fn part_reference(case: &Case) -> Option<fluidcraft::reference::PartReference> {
    let plain = case.plain_part();
    fluidcraft::reference::part_geometry(&case.in_lab().tunnel_opts(), plain.as_ref().map(|(n, s)| (n.as_str(), s.as_slice()))).ok().map(|g| g.reference())
}

/// Whether a run of `case` records the flow Courant number in samples.csv: a finite-volume run
/// in time.
pub(crate) fn writes_courant(case: &Case) -> bool {
    matches!(case.solver.method, fluidcraft::case::SolverMethod::FvRans { .. })
        && case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics)).is_some_and(|p| p.time == Time::Transient)
}

/// The force along X, Y, Z and its moment about `about` around X, Y, Z: the samples every
/// report is computed from.
fn force_specs(about: [f64; 3]) -> Vec<ReportSpec> {
    let axis = |i: usize| {
        let mut d = [0.0; 3];
        d[i] = 1.0;
        d
    };
    let forces = ["Fx", "Fy", "Fz"].iter().enumerate().map(|(i, n)| ReportSpec { id: n.to_string(), quantity: ReportQuantity::Force { body: None, direction: axis(i) } });
    let moments = ["Mx", "My", "Mz"].iter().enumerate().map(|(i, n)| ReportSpec { id: n.to_string(), quantity: ReportQuantity::Moment { body: None, axis: axis(i), origin: about } });
    forces.chain(moments).collect()
}

/// What the solver samples for point probes: the three velocity components and the pressure
/// at each point (`probe <k> u0..u2`, `probe <k> p`).
fn probe_field_specs(probes: &[fluidcraft::case::ProbeSpec]) -> Vec<ReportSpec> {
    let mut v = vec![];
    for (k, s) in probes.iter().enumerate() {
        for a in 0..3 {
            v.push(ReportSpec { id: format!("probe {k} u{a}"), quantity: ReportQuantity::FieldAt { field: "Velocity".into(), point: s.at, component: a } });
        }
        v.push(ReportSpec { id: format!("probe {k} p"), quantity: ReportQuantity::FieldAt { field: "Pressure".into(), point: s.at, component: 0 } });
    }
    v
}

/// What the solver samples for `reports`: the force and moment about the origin (samples hold
/// it so, as the lattice solver's do), the point probes, and the loads on named surfaces. A run
/// takes them again when its reports change while it goes, from its next sample on.
fn report_specs(reports: &ObjectList<Report>) -> (Vec<ReportSpec>, Vec<fluidcraft::case::ProbeSpec>, Vec<fluidcraft::case::SurfaceLoadSpec>) {
    let mut specs = force_specs([0.0; 3]);
    let probes = fluidcraft::case::probe_specs(reports);
    specs.extend(probe_field_specs(&probes));
    (specs, probes, fluidcraft::case::surface_load_specs(reports))
}

/// The point probes' values among `samples`, what the solver sampled for them ([`report_specs`]),
/// as a run's sample keeps them.
fn probe_slots(probes: &[fluidcraft::case::ProbeSpec], samples: &[fluidcraft_case::solver::Sample]) -> [(u64, f64); fluidcraft::case::MAX_PROBES] {
    let at = |id: String| samples.iter().find(|s| s.id == id).map_or(f64::NAN, |s| s.value);
    let values: Vec<f64> = probes.iter().enumerate().map(|(k, p)| p.quantity.of([0, 1, 2].map(|a| at(format!("probe {k} u{a}"))), at(format!("probe {k} p")))).collect();
    Sample::probe_slots(probes, &values)
}

/// The same for the forces and moments on named surfaces, from `loads`, the solver's on each of
/// its wall surfaces.
fn load_slots(specs: &[fluidcraft::case::SurfaceLoadSpec], loads: &[fluidcraft_case::solver::SurfaceLoad]) -> [(u64, f64); fluidcraft::case::MAX_SURFACE_REPORTS] {
    let values: Vec<f64> = specs.iter().map(|s| s.value(loads).unwrap_or(f64::NAN)).collect();
    Sample::load_slots(specs, &values)
}

/// The value of sample `id` among `samples`, 0 when the solver has none (a moment from a
/// solver that does not compute moments).
fn sampled(samples: &[fluidcraft_case::solver::Sample], id: &str) -> f64 {
    samples.iter().find(|s| s.id == id).map_or(0.0, |s| s.value)
}

/// Restart files of a run: how often to save them, and the file to continue from; and how far
/// its first stretch goes (until the stopping criteria say so, unless Step started it).
#[derive(Clone, Debug, Default)]
pub struct Restart {
    pub autosave: fluidcraft_case::restart::AutosaveSettings,
    pub resume: Option<std::path::PathBuf>,
    /// What the run takes along of the one that saved that file.
    pub earlier: Option<Arc<crate::earlier::Earlier>>,
    pub budget: crate::run::Budget,
}

/// What a finite-volume run has beside its solver that goes on from step to step.
#[derive(Clone, Copy, Default)]
struct Beside<'a> {
    body: Option<&'a SixDof>,
    mooring: Option<&'a crate::mooring::MooringRun>,
    particles: Option<&'a crate::particles::ParticleRun>,
}

/// A restart file of a finite-volume run: the solver and what it has beside it, the run's step
/// count and the time step `dt` its next step takes.
fn restart_writer(solver: &dyn Solver, beside: Beside, steps: usize, dt: f64) -> Writer {
    let mut w = fluidcraft_case::restart::writer(steps as u64, solver.time());
    w.str("run/solver", "fv");
    w.f64("run/dt", dt);
    w.scope("flow", |w| solver.save(w));
    if let Some(b) = beside.body {
        w.object("body", b);
    }
    if let Some(m) = beside.mooring {
        m.save(&mut w);
    }
    if let Some(p) = beside.particles {
        p.save(&mut w);
    }
    w
}

fn state_bytes(s: &dyn Solver) -> Vec<u8> {
    let mut w = Writer::new();
    s.save(&mut w);
    w.finish()
}

/// Run the job on this thread. Answers requests between chunks: snapshots of the fields and VTK
/// files of them; velocity-plane pictures are refused with the reason.
pub fn run(job: FvJob, stopping: ObjectList<StopCriterion>, reports: ObjectList<Report>, rec: Option<(RunWriter, SaveFieldsSettings)>, sink: &dyn Fn(RunEvent), rx: Receiver<RunRequest>) {
    run_live(job, stopping, reports, None, rec, sink, Requests::new(rx), Restart::default())
}

/// [`run`], also sending live snapshots of the fields ([`RunEvent::Fields`]) as `live`'s scenes
/// ask for them, when it is given.
/// Set the pressure linear solver and its multigrid cycle on this thread (the run's own), as the
/// case has them: automatic takes AMG from `auto_min_cells` cells, DIC below.
pub fn apply_pressure_solver(case: &fluidcraft::case::Case) {
    use fluidcraft::linear_solver::{AmgCycle, LinearSolver};
    use fluidcraft_fv::solve::{self, Cycle, SymSolver};
    let o = &case.solver.amg;
    solve::set_sym_solver(match case.solver.linear_solver {
        LinearSolver::Auto => SymSolver::Auto,
        LinearSolver::Dic => SymSolver::Dic,
        LinearSolver::Amg => SymSolver::Amg,
    });
    solve::set_amg_settings(solve::AmgSettings {
        cycle: match o.cycle {
            AmgCycle::V => Cycle::V,
            AmgCycle::W => Cycle::W,
            AmgCycle::F => Cycle::F,
        },
        pre_sweeps: o.pre_sweeps.max(1),
        post_sweeps: o.post_sweeps.max(1),
        auto_min_cells: o.auto_min_cells,
        ..solve::AmgSettings::default()
    });
}

thread_local! {
    /// Set on a run's thread when its automatic threads were cut down for a small mesh
    /// ([`fluidcraft_fv::cores::pool_for_cells_leaving`]), for the note that says so.
    pub(crate) static SIZED_FOR_MESH: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The cells a finite-volume run says it has in its summary ("...; 136590 cells; steady").
pub(crate) fn cells_of(summary: &str) -> Option<usize> {
    summary.split("; ").find_map(|s| s.strip_suffix(" cells")?.parse().ok())
}

/// Whether a finite-volume run says in its summary that it is steady: it counts iterations, and what
/// its files call the time is that count.
pub(crate) fn steady_of(summary: &str) -> bool {
    summary.split("; ").any(|s| s == "steady")
}

/// What a finite-volume run warns about in its summary ("...; steady; warning: a still wall ...").
pub(crate) fn notes_of(summary: &str) -> impl Iterator<Item = &str> {
    summary.split("; warning: ").skip(1)
}

/// The cells the run's mesh has, when that is known before the run makes it: a generated or block
/// mesh's count, or an imported mesh's (read from its file). Cancel while it is read stops the run,
/// as Stop does.
pub(crate) fn cells_before_run(case: &fluidcraft::case::Case, part_box: Option<([f64; 3], [f64; 3])>, sink: &dyn Fn(RunEvent), rx: &mut Requests) -> Option<usize> {
    if let Some(n) = fluidcraft::linear_solver::mesh_cells(case) {
        return Some(n);
    }
    let imported = matches!(case.active_mesh().map(|m| &m.kind), Some(MeshKind::Polyhedral { source: PolySource::File { .. } }));
    if !imported {
        return None;
    }
    let read = crate::mesh::for_run(case, part_box, &|_| {}, &mut watch_mesh(sink, rx));
    match read {
        Ok((m, _)) => Some(m.mesh.n_cells()),
        Err(e) => {
            if e == crate::meshjob::CANCELLED {
                rx.stop();
            }
            None
        }
    }
}

/// What a run does while its mesh is made: tells which job makes it, once, and says whether the
/// run was asked to stop.
fn watch_mesh<'a>(sink: &'a dyn Fn(RunEvent), rx: &'a mut Requests) -> impl FnMut(Option<&Arc<crate::meshjob::Job>>) -> bool + 'a {
    let mut told = false;
    move |job| {
        if let Some(job) = job.filter(|_| !told) {
            told = true;
            sink(RunEvent::Meshing(job.clone()));
        }
        rx.stop_asked()
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_live(
    job: FvJob,
    stopping: ObjectList<StopCriterion>,
    reports: ObjectList<Report>,
    live: Option<ObjectList<Scene>>,
    mut rec: Option<(RunWriter, SaveFieldsSettings)>,
    sink: &dyn Fn(RunEvent),
    mut rx: Requests,
    restart: Restart,
) {
    let fail = |rec: &mut Option<(RunWriter, SaveFieldsSettings)>, e: String| {
        if let Some((w, _)) = rec.as_mut() {
            crate::run::close(w, "failed", e.clone(), sink);
        }
        sink(RunEvent::Error(e))
    };
    let mut case = job.case;
    // the parts' surfaces as they are made now: each is a patch of the mesh, which the solver
    // binds to the boundary that names it
    fluidcraft::parts::forget_failed_surface_names();
    case.sync_setup_parts();
    // the tables boundaries follow (Given as: Table, profiles from tables), read from the case's tables,
    // and the functions, read with its parameters
    if let Err(e) = case.bake_tables().and_then(|_| case.read_functions()) {
        return fail(&mut rec, e);
    }
    // Single precision for the finite-volume solver is mixed precision: the linear solves of
    // this thread (the run's own) work in 32 bits, the residuals and the solution in 64.
    fluidcraft_fv::solve::set_arith(match case.solver.precision() {
        fluidcraft::case::Precision::Single => fluidcraft_fv::solve::Arith::Mixed,
        fluidcraft::case::Precision::Double => fluidcraft_fv::solve::Arith::Double,
    });
    apply_pressure_solver(&case);
    fluidcraft_fv::solve::take_mixed_stats();
    let n_threads = rayon::current_num_threads();
    let per_core = if case.solver.numerics.threads.is_some() || fluidcraft_case::numerics::FvNumerics::env_threads().is_some() {
        ""
    } else if SIZED_FOR_MESH.with(|c| c.get()) {
        ", fewer than the computer has because the mesh is small"
    } else if fluidcraft_fv::cores::automatic_pinning() {
        ", one per performance core"
    } else {
        ""
    };
    sink(RunEvent::Note(format!("runs on {n_threads} CPU thread{}{per_core}", if n_threads == 1 { "" } else { "s" })));
    if !matches!(case.active_mesh().map(|m| &m.kind), Some(MeshKind::Polyhedral { .. })) {
        return fail(&mut rec, "the finite-volume solver needs a polyhedral mesh (solver.use_mesh)".into());
    }
    let Some(region) = case.setup.regions.get(0).map(|r| r.name.clone()) else {
        return fail(&mut rec, "the setup has no region to solve".into());
    };
    let free_surface = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics)).is_some_and(|p| matches!(p.phases, Phases::FreeSurface { .. }));
    let phys = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics));
    // Eulerian multiphase (two-fluid) runs on its own solver (fluidcraft_fv::eulerian)
    let eulerian = phys.is_some_and(|p| p.eulerian.is_some());
    // conducting solids couple to the pressure-based solver's energy equation only
    let density_based = matches!(case.solver.method, fluidcraft::case::SolverMethod::FvDensity { .. });
    if !case.setup.solids.is_empty() && eulerian {
        return fail(&mut rec, "solids that conduct heat do not run with the Eulerian multiphase model yet: delete the solids, or switch the Eulerian model off (eulerian.set with null)".into());
    }
    if !case.setup.solids.is_empty() && (free_surface || density_based) {
        return fail(&mut rec, "solids that conduct heat run with the pressure-based finite-volume solver: the free-surface and density-based solvers do not exchange heat with them yet".into());
    }
    // A free body is coupled to the free-surface run through whole-domain motion, or through
    // an overset hull zone that follows it over a fixed sea.
    let mut body: Option<SixDof> = None;
    let sea = case.setup.regions.get(0).and_then(|r| r.sea_mesh.clone());
    if let Some(sea) = sea.as_ref().filter(|s| free_surface && s.body_mesh_motion.value == BodyMeshMotion::Overset) {
        let level = phys.and_then(|p| match p.initial {
            Initial::CalmWater { level } => Some(level),
            _ => None,
        });
        match overset_drop(&case, &region, sea, phys.and_then(|p| p.gravity), level.unwrap_or(0.0)) {
            Ok((mut r, b, notes)) => {
                let cells = r.solver.m.n_cells();
                free_surface_limits(phys, &mut r);
                return run_solver(Box::new(r), cells, notes, Some(b), &case, job.part_box, None, stopping, reports, live, rec, sink, rx, restart, None, None, true);
            }
            Err(e) => return fail(&mut rec, e),
        }
    }
    // what this solver does not take is said before the mesh is made, which can take minutes.
    // Periodic pairs and mesh interfaces are joined by the pressure-based solver only; the
    // free-surface solver glues mesh interfaces (a sliding rotor's) and says itself what it
    // does not take (periodic pairs, mixing planes)
    if let Some(r) = case.setup.regions.get(0).filter(|r| density_based && (!r.periodic.is_empty() || !r.interfaces.is_empty())) {
        return fail(&mut rec, format!("region {} has periodic pairs or mesh interfaces, which the density-based solver does not join yet (at regions/{}). Delete them (setup.delete), or run single-phase, constant-density flow on the pressure-based solver", r.name, r.name));
    }
    if !case.setup.fsi.is_empty() && (free_surface || eulerian || density_based) {
        return fail(&mut rec, "FSI runs with the pressure-based single-phase solver for now: remove the FSI coupling, or switch to it".into());
    }
    if (free_surface || density_based) && crate::particles::region_model(&case.setup).is_some() {
        return fail(&mut rec, "particles are tracked with the pressure-based finite-volume solver only: switch them off in the physics (particles.set with particles null), or use the pressure-based solver".into());
    }
    // the mesh is made the one way Generate mesh and Studio's mesh scene make it (the automated
    // mesh of a sea region from its sea plan, with the hull cut in); a generated mesh that is up
    // to date is used as it is, and the output says which
    let (made, recipe) = match crate::mesh::for_run(&case, job.part_box, &|n| sink(RunEvent::Note(n)), &mut watch_mesh(sink, &mut rx)) {
        Ok(x) => x,
        // stopped, by Stop on the run or Cancel on its mesh: there is no solution to go on with
        Err(e) if e == crate::meshjob::CANCELLED => {
            let reason = "stopped while its mesh was made".to_string();
            if let Some((w, _)) = rec.as_mut() {
                crate::run::close(w, "stopped", reason.clone(), sink);
            }
            return sink(RunEvent::Finished { stopped: true, reason });
        }
        Err(e) => return fail(&mut rec, e),
    };
    let mut notes = made.warnings.clone();
    let mut sea_reference = None;
    // the parts' own surfaces, which the insides of conducting solid parts are meshed from
    let mut solid_meshes = SolidMeshes::FromFluidMesh;
    match &*recipe {
        crate::mesh::Recipe::Auto(plan) => {
            notes.extend(plan_y_plus_note(plan.y_plus.value, phys));
            if !case.setup.solids.is_empty() {
                solid_meshes = match crate::inside::materials(&case) {
                    None => SolidMeshes::Surfaces(plan.parts.clone()),
                    Some(Ok(walls)) => SolidMeshes::Walls(walls),
                    Some(Err(e)) => return fail(&mut rec, e),
                };
            }
        }
        crate::mesh::Recipe::Sea { reference, .. } => sea_reference = Some(*reference),
        _ => {}
    }
    // the solver takes the mesh: a mesh also kept for the next runs is copied
    let mesh = match Arc::try_unwrap(made) {
        Ok(m) => Arc::try_unwrap(m.mesh).unwrap_or_else(|a| (*a).clone()),
        Err(a) => (*a.mesh).clone(),
    };
    let cells = mesh.n_cells();
    match memory_note(cells, crate::cost::memory_per_cell(&case.solver.method), Left::now()) {
        Ok(note) => notes.extend(note),
        Err(e) => return fail(&mut rec, e),
    }
    // a run in time without a free surface picks its time step from the cell smallest along the flow
    let transient = phys.is_some_and(|p| p.time == Time::Transient);
    let along = (transient && !free_surface && !matches!(case.solver.method, fluidcraft::case::SolverMethod::FvDensity { .. }))
        .then(|| smallest_cell_along(&mesh, &wall_faces(&mesh, case.setup.regions.get(0)), flow_direction(&case.setup, phys)));
    // Lagrangian particles ride on the pressure-based solver's flow (crate::particles)
    let mut particles = if free_surface || density_based {
        None
    } else {
        let ctx = context(&case, job.part_box);
        match crate::particles::ParticleRun::for_case(&case, &mesh, (ctx.speed, ctx.length)).transpose() {
            Ok(p) => p,
            Err(e) => return fail(&mut rec, format!("particles: {e}")),
        }
    };
    // The free body of a free-surface run, with the pose its mesh is made in (round the boat as its geometry is drawn, or as the sea's
    // plan has it) and the pose it starts in, where a launch leaves it.
    let mut start = None;
    if free_surface && !eulerian {
        let level = phys.and_then(|p| match p.initial {
            Initial::CalmWater { level } => Some(level),
            _ => None,
        });
        match free_body(&case.setup, phys.and_then(|p| p.gravity), level.unwrap_or(0.0), hull_surface(&case).as_ref()) {
            Some(Ok((b, sp))) => {
                body = Some(b);
                start = Some((sea_reference.unwrap_or(sp.reference), sp.state));
            }
            Some(Err(e)) => return fail(&mut rec, e),
            None => {}
        }
    }
    let mut film: Option<fluidcraft_fv::film::FilmLink> = None;
    let built: Result<Box<dyn Solver>, SolverError> = if eulerian && !density_based {
        fluidcraft_fv::eulerian::case::eulerian_run(&case.setup, &region, mesh).map(|(r, n)| {
            notes.extend(n);
            Box::new(r) as Box<dyn Solver>
        })
    } else if eulerian {
        Err(SolverError::new("the Eulerian multiphase model runs on the pressure-based solver: switch the solver to it (solver.set), or the Eulerian model off"))
    } else if free_surface {
        let built = match &start {
            Some((drawn, start)) => fluidcraft_fv::vof::case::free_surface_run_started(&case.setup, &region, mesh, drawn, start),
            None => fluidcraft_fv::vof::case::free_surface_run(&case.setup, &region, mesh),
        };
        match built {
            Ok((mut r, names)) => {
                free_surface_limits(phys, &mut r);
                notes.extend(free_surface_notes(&case, &r, &names));
                // the GPU: yours, or by the numerics' automatic rule; what keeps the case on the CPU (a body that moves the
                // mesh, wave inlets, heat, …) is said in the device the run starts with
                if case.solver.numerics.wants_gpu(cells) {
                    let mixed = case.solver.precision() == fluidcraft::case::Precision::Single;
                    let _ = r.use_gpu(mixed, case.solver.numerics.device.is_some());
                }
                Ok(Box::new(r) as Box<dyn Solver>)
            }
            Err(e) => Err(e),
        }
    } else if let fluidcraft::case::SolverMethod::FvDensity { flux, .. } = case.solver.method {
        let flux = match flux {
            fluidcraft::case::GasFlux::Hllc => FluxScheme::Hllc,
            fluidcraft::case::GasFlux::Hlle => FluxScheme::Hlle,
            fluidcraft::case::GasFlux::AusmPlusUp => FluxScheme::AusmPlusUp,
            fluidcraft::case::GasFlux::Rusanov => FluxScheme::Rusanov,
        };
        GasSolver::from_setup(&case.setup, &region, mesh, flux).map(|mut s| {
            // the GPU: yours, or by the numerics' automatic rule (the pressure-based solver's). What keeps a case on the CPU is said in the
            // device the run starts with ("CPU (GPU not used: why)"), and the case runs on the CPU as it always did.
            if case.solver.numerics.wants_gpu(cells) {
                let _ = s.use_gpu(case.solver.numerics.device.is_some());
            }
            Box::new(s) as Box<dyn Solver>
        })
    } else if !case.setup.fsi.is_empty() {
        // the structure on the coupled walls; mode files are taken from the case file's folder
        // when it was read
        fluidcraft_fsi::setup::build(&case.setup, &region, mesh, std::path::Path::new(".")).map(|mut s| {
            // what the functions the boundaries' values follow come to
            s.fv.function_notes().iter().for_each(|n| sink(RunEvent::Note(n.clone())));
            // the liquid film on the walls: the droplets join it, a steady run settles it at the end
            film = s.fv.film().cloned();
            if let (Some(p), Some(f)) = (particles.as_mut(), film.clone()) {
                p.set_film(f, &mut notes);
            }
            // two-way coupling: the particles' drag on the fluid (tracked on the mesh as built)
            if let Some(src) = particles.as_ref().and_then(|p| p.source()) {
                s.fv.flow.add_momentum_source(Box::new(src));
            }
            // evaporating droplets: their heat and vapour into the energy and vapour equations
            if let Some(p) = particles.as_ref() {
                let (centres, mut told) = (s.fv.flow.m.mesh.cell_centres().to_vec(), vec![]);
                p.attach_scalars(&mut s.fv.flow.scalars, &centres, &mut told);
                told.into_iter().for_each(|n| sink(RunEvent::Note(n)));
            }
            if let Some((w, _)) = rec.as_ref() {
                if let Err(e) = s.record_to(&w.dir.join("fsi.csv")) {
                    sink(RunEvent::Note(format!("could not write the FSI record: {e}")));
                }
            }
            Box::new(s) as Box<dyn Solver>
        })
    } else {
        FvSolver::with_solids(&case.setup, &region, mesh, solid_meshes).map(|mut s| {
            notes.extend(s.solid_notes().iter().cloned());
            // what the functions the boundaries' values follow come to
            s.function_notes().iter().for_each(|n| sink(RunEvent::Note(n.clone())));
            // the GPU: yours, or by the numerics' automatic rule. What keeps a case on the CPU is said in the device
            // the run starts with ("CPU (GPU not used: why)"), and the case runs on the CPU as it always did.
            if case.solver.numerics.wants_gpu(cells) {
                let mixed = case.solver.precision() == fluidcraft::case::Precision::Single;
                let _ = s.use_gpu(mixed, case.solver.numerics.device.is_some());
            }
            // the liquid film on the walls: the droplets join it, a steady run settles it at the end
            film = s.film().cloned();
            if let (Some(p), Some(f)) = (particles.as_mut(), film.clone()) {
                p.set_film(f, &mut notes);
            }
            // two-way coupling: the particles' drag on the fluid
            if let Some(src) = particles.as_ref().and_then(|p| p.source()) {
                s.flow.add_momentum_source(Box::new(src));
            }
            // evaporating droplets: their heat and vapour into the energy and vapour equations
            if let Some(p) = particles.as_ref() {
                let centres = s.flow.m.mesh.cell_centres().to_vec();
                p.attach_scalars(&mut s.flow.scalars, &centres, &mut notes);
            }
            Box::new(s) as Box<dyn Solver>
        })
    };
    let mut solver = match built {
        Ok(s) => s,
        Err(e) => return fail(&mut rec, explain(e)),
    };
    // the numerics you set (Solver > Numerics); the solver keeps its own for the others
    if case.numerics_refused().is_none() {
        solver.set_numerics(&case.solver.numerics);
        if let Some(n) = case.solver.numerics.describe(case.numerics_shape()) {
            sink(RunEvent::Note(format!("numerics you set: {n}")));
        }
    }
    run_solver(solver, cells, notes, body, &case, job.part_box, along, stopping, reports, live, rec, sink, rx, restart, particles, film, sea_reference.is_some())
}

/// The way the flow goes, which the time step of a run in time looks along: the start velocity's, else the main inlet's, else X.
fn flow_direction(setup: &Setup, phys: Option<&Continuum>) -> [f64; 3] {
    let start = phys.and_then(|p| match p.initial {
        Initial::Uniform { velocity } => fluidcraft_case::setup::unit(velocity),
        _ => None,
    });
    let inlet = || setup.regions.get(0).and_then(fluidcraft::model::main_inlet).and_then(|b| b.inflow_direction());
    start.or_else(inlet).unwrap_or([1.0, 0.0, 0.0])
}

/// The faces of `mesh` on no-slip walls, as the region's boundaries have them (a mesh from a file only guesses from a surface's name).
fn wall_faces(mesh: &fluidcraft_mesh::PolyMesh, region: Option<&Region>) -> Vec<usize> {
    use fluidcraft_mesh::{Patch, PatchKind};
    let wall = |p: &&Patch| match region.and_then(|r| r.boundary_for(&p.name)) {
        _ if p.kind == PatchKind::Empty => false,
        Some(b) => matches!(b.kind, BoundaryKind::Wall { slip: false }),
        None => p.kind == PatchKind::Wall,
    };
    mesh.patches().iter().filter(wall).flat_map(|p| p.faces()).collect()
}

/// The cell of `mesh` smallest along the unit direction `d`, m: the one a flow along `d`
/// crosses fastest, twice its volume over the area it shows that flow (a box's length along
/// `d`). A flow of speed U along `d` has the Courant number U Δt / h in it. The thin cells along
/// the wall faces `walls` do not count ([`fluidcraft_fv::scale_resolving::away_from_walls`]): the
/// flow goes along them. A wing's leading edge has cells of 3.5 µm across it, where the air stands
/// still; they asked for steps of 0.35 µs in a wind of 10 m/s. Nor do single slivers
/// ([`fluidcraft_fv::scale_resolving::as_the_cells_around`]).
pub fn smallest_cell_along(mesh: &fluidcraft_mesh::PolyMesh, walls: &[usize], d: [f64; 3]) -> f64 {
    let (own, nb, sf, vol) = (mesh.owner(), mesh.neighbour(), mesh.face_areas(), mesh.cell_volumes());
    let mut shown = vec![0.0; mesh.n_cells()];
    for f in 0..mesh.n_faces() {
        let a = (d[0] * sf[f][0] + d[1] * sf[f][1] + d[2] * sf[f][2]).abs();
        shown[own[f]] += a;
        if f < mesh.n_internal_faces() {
            shown[nb[f]] += a;
        }
    }
    let along: Vec<f64> = vol.iter().zip(&shown).map(|(v, a)| if *a > 0.0 { 2.0 * v / a } else { f64::INFINITY }).collect();
    let (along, away) = (fluidcraft_fv::scale_resolving::as_the_cells_around(mesh, &along, f64::min), fluidcraft_fv::scale_resolving::away_from_walls(mesh, walls));
    along.iter().zip(&away).filter(|(_, away)| **away).map(|(h, _)| *h).fold(f64::INFINITY, f64::min)
}

/// The speed a run in time picks its time step for, m/s: the fastest inflow or the starting
/// velocity, whichever is larger (what the solver takes for an LES or DES too).
pub fn reference_speed(setup: &Setup, phys: &Continuum) -> f64 {
    let inflow = setup.regions.iter().filter(|r| r.physics == phys.name).flat_map(|r| r.boundaries.iter()).fold(0.0, |u: f64, b| match b.kind {
        fluidcraft_case::setup::BoundaryKind::Inlet { speed, .. } => u.max(speed.abs()),
        _ => u,
    });
    let start = match &phys.initial {
        Initial::Uniform { velocity } => velocity.iter().map(|v| v * v).sum::<f64>().sqrt(),
        _ => 0.0,
    };
    inflow.max(start)
}

/// The time step a finite-volume run in time without a free surface takes when you set none,
/// with its rule and inputs: an LES or DES the one the solver picked by its own rule
/// (`scale_resolving`, s: Courant number ½ or 1 on its smallest resolved cell), any other run
/// Courant number 1 on its cell smallest along the flow away from walls (`along`, m), both at the
/// [`reference_speed`]; with a sliding mesh the one that turns its fastest rotor 1° (an LES or
/// DES the smaller of that and its own, which the solver gives as `scale_resolving` then); with
/// far-field noise no longer than resolves the noise's highest frequency. `None` when nothing
/// gives one: the flow has no speed, no rotor slides and there is no noise.
pub fn automatic_time_step(setup: &Setup, phys: &Continuum, scale_resolving: Option<f64>, along: Option<f64>) -> Option<fluidcraft_case::Resolved<f64>> {
    use fluidcraft_case::{rotation, Input, Resolved, Source};
    let rotor = rotation::fastest_sliding_rpm(setup, &phys.name).filter(|w| *w > 0.0);
    let flow = match rotor {
        // an LES or DES whose own step is the smaller
        Some(rpm) if scale_resolving.is_some_and(|dt| phys.turbulence.is_scale_resolving() && dt < rotation::sliding_time_step(rpm) * (1.0 - 1e-9)) => {
            flow_time_step(setup, phys, scale_resolving, along).or(scale_resolving.map(|dt| {
                Resolved::auto(dt, "dt.scale_resolving", "an LES or DES steps at its own Courant number on its smallest resolved cell, here shorter than a sliding rotor's step", vec![])
            }))
        }
        // the rotor turns 1° a step: as the set-up gives it (rotation::refresh_time_step) when it does
        Some(rpm) => {
            let turn = rotation::sliding_time_step(rpm);
            let kept = Some(&phys.time_step).filter(|r| !r.locked && r.value == turn && matches!(&r.source, Source::Auto { rule, .. } if rule == rotation::SLIDING_TIME_STEP_RULE));
            Some(kept.cloned().unwrap_or_else(|| {
                Resolved::auto(
                    turn,
                    rotation::SLIDING_TIME_STEP_RULE,
                    "Δt = 1/(6 rpm): the fastest sliding rotor turns 1° per time step (0.5° to 2° recommended, ITTC 2014)",
                    vec![Input::new("rotation rate", format!("{rpm} rpm"))],
                )
            }))
        }
        None => flow_time_step(setup, phys, scale_resolving, along),
    };
    let noise = fluidcraft_acoustics::farfield::auto_time_step(setup.acoustics.as_ref());
    let (Some(n), Some(f)) = (noise.filter(|n| flow.as_ref().is_none_or(|r| *n < r.value)), setup.acoustics.as_ref().and_then(|a| a.max_frequency)) else {
        return flow;
    };
    let per = fluidcraft_acoustics::farfield::POINTS_PER_WAVE;
    let mut inputs = vec![Input::new("highest frequency of the far-field noise", format!("{f} Hz")), Input::new("time steps a period", per)];
    if let Some(r) = &flow {
        inputs.push(Input::new("time step from the flow (Courant number)", format!("{:.3e} s", r.value)));
    }
    Some(Resolved::auto(n, "dt.noise", format!("short enough for the far-field noise's highest frequency, {per} time steps a period: Δt = 1 / ({per} f)"), inputs))
}

/// The time step the flow alone gives a run in time: see [`automatic_time_step`].
fn flow_time_step(setup: &Setup, phys: &Continuum, scale_resolving: Option<f64>, along: Option<f64>) -> Option<fluidcraft_case::Resolved<f64>> {
    use fluidcraft_case::{Input, Resolved};
    let u = reference_speed(setup, phys);
    if !(u > 0.0 && u.is_finite()) {
        return None;
    }
    let speed = Input::new("reference speed (fastest inflow or starting velocity)", format!("{u} m/s"));
    if let (Some(dt), true) = (scale_resolving, phys.turbulence.is_scale_resolving()) {
        let (co, model) = if phys.turbulence == Turbulence::Les {
            (fluidcraft_fv::scale_resolving::LES_COURANT, "an LES")
        } else if phys.turbulence == Turbulence::KOmegaSstSas {
            // SST-SAS steps as a DES: Courant 1 away from walls
            (fluidcraft_fv::scale_resolving::DES_COURANT, "an SST-SAS")
        } else {
            (fluidcraft_fv::scale_resolving::DES_COURANT, "a DES")
        };
        return Some(Resolved::auto(
            dt,
            "dt.scale_resolving",
            format!("{model} steps at its own Courant number on its smallest resolved cell (the cube root of its volume; a DES or SAS the cells away from walls) at the reference speed: Δt = Co · Δ / U"),
            vec![Input::new("Courant number", co), Input::new("smallest resolved cell", length(dt * u / co)), speed],
        ));
    }
    let h = along.filter(|h| h.is_finite() && *h > 0.0)?;
    let co = fluidcraft_case::setup::TimeStepping::COURANT;
    Some(Resolved::auto(
        co * h / u,
        "dt.courant",
        "Courant number 1 on the cell smallest along the flow at the reference speed: Δt = Co · h / U. The thin cells along walls do not count, since the flow goes along them",
        vec![Input::new("Courant number", co), Input::new("smallest cell along the flow", length(h)), speed],
    ))
}

/// A cell size for an explanation: in m with three decimals, in mm below 10 cm.
fn length(h: f64) -> String {
    if h >= 0.1 {
        format!("{h:.3} m")
    } else {
        format!("{:.3} mm", h * 1e3)
    }
}

/// A free-surface run's own time-step limits from the physics' adaptive time steps, when you
/// set them: its largest flow Courant number, largest time step (without one it keeps its own,
/// 0.01 s) and growth a step; its first time step follows them.
pub fn free_surface_limits(phys: Option<&Continuum>, r: &mut fluidcraft_fv::vof::run::FreeSurfaceRun) {
    let set = phys.filter(|p| p.time_stepping.locked).map(|p| p.time_stepping.value);
    if let Some(TimeStepping::Adaptive { target_max_courant, max_dt, max_change_factor, max_alpha_substeps, .. }) = set {
        let c = &mut r.control;
        c.max_courant = target_max_courant;
        if max_dt > 0.0 {
            c.max_dt = max_dt;
        }
        c.max_growth = max_change_factor;
        c.max_alpha_substeps = max_alpha_substeps.max(1);
        r.refresh_dt();
    }
}

/// What a free-surface run says when it starts: a turbulence model that the physics has and the run goes without (no no-slip wall), and
/// what its solver sees on the mesh it got that no check before the run has said: levels outside an open side, open sides that waves come
/// back from, damping zones of too few cells.
pub fn free_surface_notes(case: &Case, r: &fluidcraft_fv::vof::run::FreeSurfaceRun, names: &fluidcraft_fv::vof::case::CaseNames) -> Vec<String> {
    let said: Vec<_> = case.setup.issues().into_iter().map(|i| (i.rule, i.node)).collect();
    // in waves the check before a run asks for zones that take them in, and only waves suffer from uneven cells
    let known = |i: &fluidcraft_case::Issue| match i.rule.as_str() {
        "vof.outlet.no_damping" => names.waves.is_some(),
        "vof.mesh.surface_band" => names.waves.is_none(),
        // a start without water is meant, or said, unless it is calm water below the whole mesh
        "vof.water.none" => names.calm_level.is_none(),
        "vof.phases.density_order" => said.iter().any(|(rule, _)| rule == "physics.phases_order"),
        _ => said.iter().any(|(rule, node)| *rule == i.rule && *node == i.node),
    };
    let seen = fluidcraft_fv::vof::case::check(r, names).into_iter().filter(|i| !known(i));
    names.turbulence_note.iter().cloned().chain(seen.map(|i| i.hint.map_or(i.message.clone(), |h| format!("{} {h}", i.message)))).collect()
}

/// Mesh and build an overset lifeboat drop (`body_mesh_motion = overset`): the sea and the
/// hull zone from the sea plan, the hull zone following the free body.
/// Also returns the preflight warnings of the overset assembly, for the run summary.
pub fn overset_drop(case: &Case, region: &str, sea: &fluidcraft_case::setup::SeaMesh, gravity: Option<[f64; 3]>, level: f64) -> Result<(fluidcraft_fv::vof::run::FreeSurfaceRun, SixDof, Vec<String>), String> {
    let (meshes, b, sp) = overset_meshes(case, sea, gravity, level)?;
    let mut notes = meshes.warnings.clone();
    let (r, names) = crate::overset_sea::run(&case.setup, region, meshes, &sp).map_err(explain)?;
    notes.extend(free_surface_notes(case, &r, &names));
    Ok((r, b, notes))
}

/// The sea and hull-zone meshes of an overset drop, with the free body and its start pose.
fn overset_meshes(case: &Case, sea: &fluidcraft_case::setup::SeaMesh, gravity: Option<[f64; 3]>, level: f64) -> Result<(crate::overset_sea::OversetSea, SixDof, StartPose), String> {
    let hull = hull_surface(case).ok_or("overset needs the hull: import the boat's geometry as the part")?;
    let (b, sp) = match free_body(&case.setup, gravity, level, Some(&hull)) {
        Some(r) => r?,
        None => return Err("overset body motion needs a free body (bodies: motion = free)".into()),
    };
    let body = case.setup.bodies.iter().next().expect("free_body found one");
    let hull_name = body.surfaces.first().cloned().ok_or_else(|| format!("body \"{}\" lists no surface: name the hull surface it moves with", body.name))?;
    let tris: Vec<[[f64; 3]; 3]> = hull.triangles.iter().map(|t| t.map(|p| [p.x, p.y, p.z])).collect();
    let meshes = crate::overset_sea::mesh(sea, &tris, &hull_name, &sp, level)?;
    Ok((meshes, b, sp))
}

/// The sea plan, physics and hull of the first region, shared by both mesh forms of a drop:
/// (sea plan, calm-water level, gravity, hull in metres, hull surface name, start pose).
#[allow(clippy::type_complexity)]
fn sea_inputs(case: &Case) -> Result<(fluidcraft_case::setup::SeaMesh, f64, Option<[f64; 3]>, Vec<[[f64; 3]; 3]>, String, Option<StartPose>), String> {
    let sea = case.setup.regions.get(0).and_then(|r| r.sea_mesh.clone()).ok_or("the region has no sea mesh plan")?;
    let phys = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics));
    let level = phys
        .and_then(|p| match p.initial {
            Initial::CalmWater { level } => Some(level),
            _ => None,
        })
        .unwrap_or(0.0);
    let gravity = phys.and_then(|p| p.gravity);
    let hull = hull_surface(case).ok_or("the sea mesh is made around the hull: import the boat's geometry as the part")?;
    let body = case.setup.bodies.iter().next().ok_or("the sea mesh needs the boat as a body (bodies)")?;
    let hull_name = body.surfaces.first().cloned().ok_or_else(|| format!("body \"{}\" lists no surface: name the hull surface it moves with", body.name))?;
    let sp = match free_body(&case.setup, gravity, level, Some(&hull)) {
        Some(r) => Some(r?.1),
        None => None,
    };
    let tris: Vec<[[f64; 3]; 3]> = hull.triangles.iter().map(|t| t.map(|p| [p.x, p.y, p.z])).collect();
    Ok((sea, level, gravity, tris, hull_name, sp))
}

/// The single mesh of a drop with whole-domain motion ([`fluidcraft_fv::sea_mesh::whole_domain`]):
/// the sea from its plan (free-surface band, entry sphere) with the hull cut in at `hull_cell`,
/// in the pose the plan draws it in (the hand-off pose by default). Returns the mesh, the
/// mesher's warnings and the pose it was drawn in (the whole-domain motion's reference). The
/// run and Studio's mesh scene both mesh through this.
pub fn whole_domain_mesh(case: &Case) -> Result<(fluidcraft_mesh::PolyMesh, Vec<String>, fluidcraft_case::motion::RigidBodyState), String> {
    let (spec, reference) = whole_domain_spec(case)?;
    let m = fluidcraft_mesh::octree::generate(&spec).map_err(|e| format!("meshing the sea: {e}"))?;
    Ok((m.mesh, m.warnings, reference))
}

/// What [`whole_domain_mesh`] meshes, without meshing: the octree spec of the sea with the hull
/// cut in, and the pose it is drawn in.
pub fn whole_domain_spec(case: &Case) -> Result<(fluidcraft_mesh::octree::OctreeSpec, fluidcraft_case::motion::RigidBodyState), String> {
    let mut case = case.clone();
    case.sync_setup();
    let (sea, _, _, tris, hull_name, sp) = sea_inputs(&case)?;
    // a body that does not move freely stays where it is drawn
    let sp = sp.unwrap_or_else(|| {
        let cg = case.setup.bodies.iter().next().map_or([0.0; 3], |b| b.cg);
        let drawn = fluidcraft_case::motion::RigidBodyState { pos: cg, ..Default::default() };
        StartPose { state: drawn, reference: drawn, handoff: None }
    });
    Ok(fluidcraft_fv::sea_mesh::whole_domain(&sea, &tris, &hull_name, &sp))
}

/// Whether a run of the case meshes a lifeboat drop on overset meshes (the sea and a hull zone
/// that moves with the boat), made at the start of every run.
pub fn meshes_overset(case: &Case) -> bool {
    let free_surface = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics)).is_some_and(|p| matches!(p.phases, Phases::FreeSurface { .. }));
    free_surface && overset_sea_plan(case).is_some()
}

/// The automated mesh of an external-flow case ([`fluidcraft_fv::auto_mesh`]): the first
/// region's domain around the part, refined to the part and its wake, sized for the inlet's
/// flow. Returns the plan (every size with its reason) and the mesh with its quality and
/// warnings. The run and Studio's "Generate mesh" both mesh through this.
pub fn automated_mesh(case: &Case) -> Result<(fluidcraft_fv::auto_mesh::MeshPlan, fluidcraft_fv::auto_mesh::AutoMesh), String> {
    let plan = automated_plan(case)?;
    let mesh = fluidcraft_fv::auto_mesh::generate(&plan)?;
    Ok((plan, mesh))
}

/// The plan of [`automated_mesh`] without meshing, for showing its sizes.
pub fn automated_plan(case: &Case) -> Result<fluidcraft_fv::auto_mesh::MeshPlan, String> {
    use fluidcraft_fv::auto_mesh::{plan_with, Flow};
    let mut case = case.in_lab().into_owned();
    case.sync_setup();
    let (base_size, prism_layers, zones, controls) = match case.meshes.0.iter().find(|m| m.name == case.solver.mesh).map(|m| &m.kind) {
        Some(MeshKind::Polyhedral { source: PolySource::Automated { base_size, prism_layers, zones, controls } }) => (*base_size, *prism_layers, zones.clone(), controls.clone()),
        _ => (0.0, 0, vec![], Default::default()),
    };
    if let Some(e) = zones.iter().find_map(|z| z.problem()) {
        return Err(e);
    }
    let region = case.setup.regions.get(0).ok_or("the case has no fluid region")?;
    // the region's physics zones, which may ask for finer cells ("Refine the mesh here")
    let physics: Vec<fluidcraft_case::zones::PhysicsZone> = region.zones.iter().cloned().collect();
    let phys = case.setup.physics.by_name(&region.physics);
    // the way the flow comes in, which an automatic wake refinement follows, or where nothing blows the way what is warm rises
    let along = if case.in_still_fluid() {
        phys.and_then(|p| p.gravity).map(|g| g.map(|x| -x))
    } else {
        case.setup.free_stream(region).map(|f| f.velocity).or_else(|| fluidcraft::model::main_inlet(region).and_then(|b| b.inflow_direction()))
    };
    // the user's zones with cells of their own size, the physics zones' and the other settings
    // go into whichever plan the parts make
    let settled = |mut p: fluidcraft_fv::auto_mesh::MeshPlan| {
        p.zones = zones.clone();
        p.refine_physics_zones(&physics);
        if let Some(d) = along {
            p.flow_along(d);
        }
        p
    };
    let plan = |faces: &[(String, Vec<[[f64; 3]; 3]>)], domain, base, layers, flow| plan_with(faces, domain, base, layers, &controls, flow).map(settled);
    let inlet = case.inflow_speed();
    let initial = phys.and_then(|p| match p.initial {
        Initial::Uniform { velocity } => Some(velocity.iter().map(|v| v * v).sum::<f64>().sqrt()),
        _ => None,
    });
    let stream = inlet.or(initial).filter(|s| *s > 0.0).or_else(|| crate::warmth::in_still_fluid(&case).map(|r| r.speed));
    // the walls of a rotor go through the fluid as fast as its tips and the stream together
    let tips = tip_speed(&case, region);
    let speed = if tips > 0.0 { tips.hypot(stream.unwrap_or(0.0)) } else { stream.unwrap_or(1.0) };
    let material = phys.map(|p| match &p.phases {
        Phases::Single { material } => material.clone(),
        Phases::FreeSurface { liquid, .. } => liquid.clone(),
    });
    let density_based = matches!(case.solver.method, fluidcraft::case::SolverMethod::FvDensity { .. });
    // the density-based solver's viscous flow resolves the wall layer: it has no wall functions
    let laminar = phys.is_some_and(|p| matches!(p.turbulence, fluidcraft_case::setup::Turbulence::Laminar | fluidcraft_case::setup::Turbulence::KOmegaSst));
    let nu = match case.setup.free_stream(region).filter(|_| density_based) {
        // compressible: the free stream's own density, and the viscosity at its temperature
        Some(f) => material.as_ref().and_then(|n| case.setup.material(n)).map(|m| m.viscosity_law().at(f.temperature) / f.density),
        None => material.and_then(|n| case.setup.material(&n)).map(|m| m.nu()),
    }
    .unwrap_or(1.5e-5);
    // the first cell aims for the y+ the wall treatment wants (about 1; 50 for wall functions),
    // and keeps it when the physics cannot fall back to wall functions: nor can laminar flow or
    // k-ω SST on the density-based solver, whose wall heat flux comes from the first cell
    let flow = Flow {
        speed,
        nu,
        y_plus: if density_based && laminar { 1.0 } else { phys.map_or(1.0, |p| p.target_y_plus()) },
        resolve_wall: phys.is_some_and(|p| p.resolves_wall()) || (density_based && laminar),
        // the density-based solver's inviscid flow has no boundary layer: no prism layers
        inviscid: phys.is_some_and(|p| p.turbulence == fluidcraft_case::setup::Turbulence::Inviscid),
    };
    // the fluid inside the parts: its walls and openings instead of a box around them
    if let Some(made) = case.inside() {
        let made = made?;
        let fluid = crate::inside::fluid(&case, region, &made);
        let speed = crate::inside::passages(&case, region, &made).fastest.map_or(speed, |f| f.0.max(tips));
        return fluidcraft_fv::auto_mesh::inside::plan(&fluid, base_size, prism_layers, &controls, Flow { speed, ..flow }).map(settled);
    }
    // a case made of parts: each named surface of each part is its own patch ("Ball/Surface",
    // "Sting/Side"), which the setup names in the parts' wall, so a report can take one part
    // or some of its surfaces
    if !case.tunnel.parts.is_empty() {
        let s = fluidcraft::parts::surface(&case.tunnel.parts, std::path::Path::new("."))?;
        let mut faces: Vec<(String, Vec<[[f64; 3]; 3]>)> = vec![];
        let slot: Vec<usize> = s
            .groups
            .iter()
            .map(|g| match faces.iter().position(|(n, _)| n == g) {
                Some(i) => i,
                None => {
                    faces.push((g.clone(), vec![]));
                    faces.len() - 1
                }
            })
            .collect();
        for (t, &g) in s.tris.iter().zip(&s.tri_group) {
            faces[slot[g as usize]].1.push(*t);
        }
        faces.retain(|(_, t)| !t.is_empty());
        return plan(&faces, &region.domain, base_size, prism_layers, flow);
    }
    let tris = hull_surface(&case).ok_or("the automated mesh is made around the part: import the part first")?;
    let part = case.setup.parts.iter().next();
    let name = part.map_or("Part/surface".to_string(), |p| format!("{}/{}", p.name, p.surfaces.first().map_or("surface", |s| s.as_str())));
    let tris: Vec<[[f64; 3]; 3]> = tris.triangles.iter().map(|t| t.map(|p| [p.x, p.y, p.z])).collect();
    // a part in named faces is meshed face by face, each face its own patch
    let k = case.tunnel.scale;
    let faces = part.filter(|p| p.surfaces.len() > 1).and_then(|p| {
        let faces = fluidcraft::model::part_faces(&case.tunnel.stl)?;
        let same = faces.len() == p.surfaces.len() && faces.iter().all(|(n, _)| p.surfaces.contains(n));
        same.then(|| faces.into_iter().map(|(n, t)| (format!("{}/{n}", p.name), t.iter().map(|t| t.map(|v| v.map(|c| c * k))).collect())).collect::<Vec<_>>())
    });
    if let Some(faces) = faces {
        return plan(&faces, &region.domain, base_size, prism_layers, flow);
    }
    plan(&[(name, tris)], &region.domain, base_size, prism_layers, flow)
}

/// How fast the tips of the rotors in region `r` go, m/s: the rate of a rotating zone times the farthest that the parts
/// reach from its axis inside it, for the fastest of them. 0 without a rotor.
fn tip_speed(case: &Case, r: &fluidcraft_case::setup::Region) -> f64 {
    use fluidcraft_case::zones::ZoneModel;
    let rotors: Vec<_> = r
        .zones
        .iter()
        .filter_map(|z| match &z.model {
            ZoneModel::Rotating(m) if m.rpm.is_finite() && m.rpm != 0.0 => Some((&z.shape, m.omega().abs(), m.axis_of(&z.shape)?)),
            _ => None,
        })
        .collect();
    if rotors.is_empty() {
        return 0.0;
    }
    let Some(part) = crate::session::case_part_geometry(case) else { return 0.0 };
    let tips = |(shape, rate, (o, a)): &(&fluidcraft_case::setup::ZoneShape, f64, ([f64; 3], [f64; 3]))| {
        let from_the_axis = |p: &[f64; 3]| {
            let d = [0, 1, 2].map(|k| p[k] - o[k]);
            let along: f64 = (0..3).map(|k| d[k] * a[k]).sum();
            (d.iter().map(|x| x * x).sum::<f64>() - along * along).max(0.0).sqrt()
        };
        rate * part.tris.iter().flatten().filter(|p| shape.contains(**p)).map(from_the_axis).fold(0.0, f64::max)
    };
    rotors.iter().map(tips).fold(0.0, f64::max)
}

/// The sea mesh of the first region when its boat moves on overset meshes
/// (`body_mesh_motion = overset`); `None` otherwise.
pub fn overset_sea_plan(case: &Case) -> Option<&fluidcraft_case::setup::SeaMesh> {
    case.setup.regions.get(0)?.sea_mesh.as_ref().filter(|s| s.body_mesh_motion.value == BodyMeshMotion::Overset)
}

/// The overset meshes of a lifeboat drop for the Studio mesh scene, cells coloured by what
/// the assembly made of them, with the assembly's warnings. Meshes exactly what a run would.
pub fn overset_view(case: &Case) -> Result<(crate::overset_view::OversetView, Vec<String>), String> {
    let mut case = case.clone();
    case.sync_setup();
    let sea = overset_sea_plan(&case).ok_or("the sea mesh does not use overset (body_mesh_motion)")?.clone();
    let phys = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics));
    let level = phys.and_then(|p| match p.initial {
        Initial::CalmWater { level } => Some(level),
        _ => None,
    });
    let gravity = phys.and_then(|p| p.gravity);
    let (meshes, _, _) = overset_meshes(&case, &sea, gravity, level.unwrap_or(0.0))?;
    Ok((meshes.view(), meshes.warnings))
}

/// How fast a run goes: wall-clock seconds per step, over the last half second or so.
struct Pace {
    since: Instant,
    steps: usize,
    per_step: f64,
    /// The process memory, read with the pace.
    memory: Option<u64>,
}

impl Pace {
    fn new() -> Pace {
        Pace { since: Instant::now(), steps: 0, per_step: 0.0, memory: None }
    }

    /// Count a step done; the seconds per step, over about the last half second (when the
    /// process memory is read too).
    fn step(&mut self) -> f64 {
        self.steps += 1;
        let el = self.since.elapsed().as_secs_f64().max(1e-9);
        if el >= 0.5 || self.per_step == 0.0 {
            self.per_step = el / self.steps as f64;
            (self.since, self.steps) = (Instant::now(), 0);
            self.memory = fluidcraft_mesh::memory::held();
        }
        self.per_step
    }

    /// What a run on `cells` cells that has gone for `elapsed` seconds reads about itself.
    fn read(&self, q: fluidcraft::reports::SystemQuantity, cells: usize, elapsed: f64) -> f64 {
        use fluidcraft::reports::SystemQuantity as Q;
        match q {
            Q::CellCount => cells as f64,
            Q::StepTime => self.per_step,
            Q::ElapsedTime => elapsed,
            Q::Memory => self.memory.map_or(f64::NAN, |m| m as f64),
            Q::Mlups => cells as f64 / self.per_step / 1e6,
        }
    }
}

/// Run `solver` to the end of the stopping criteria (`sea_mesh`: the mesh is the automated sea mesh
/// of a ship or lifeboat case, which has no prism layers on the hull).
#[allow(clippy::too_many_arguments)]
fn run_solver(
    mut solver: Box<dyn Solver>,
    cells: usize,
    notes: Vec<String>,
    mut body: Option<SixDof>,
    case: &Case,
    part_box: Option<([f64; 3], [f64; 3])>,
    along: Option<f64>,
    mut stopping: ObjectList<StopCriterion>,
    mut reports: ObjectList<Report>,
    mut live: Option<ObjectList<Scene>>,
    mut rec: Option<(RunWriter, SaveFieldsSettings)>,
    sink: &dyn Fn(RunEvent),
    mut rx: Requests,
    restart: Restart,
    mut particles: Option<crate::particles::ParticleRun>,
    film: Option<fluidcraft_fv::film::FilmLink>,
    sea_mesh: bool,
) {
    let fail = |rec: &mut Option<(RunWriter, SaveFieldsSettings)>, e: String| {
        if let Some((w, _)) = rec.as_mut() {
            crate::run::close(w, "failed", e.clone(), sink);
        }
        sink(RunEvent::Error(e))
    };
    // the case's hull pressure panels, recorded in the run folder after every step
    let moving = body.as_ref().and(case.setup.bodies.iter().next()).map(|b| b.name.clone());
    let mut panels = rec.as_ref().and_then(|_| crate::panels::PanelRecorder::new(&case.setup, moving.as_deref()));
    // the moving body's mooring lines, their loads added to its own every coupling iteration
    let mut mooring = match crate::mooring::MooringRun::new(&case.setup, moving.as_deref(), rec.as_ref().map(|(w, _)| w.dir.as_path())) {
        Ok(m) => m,
        Err(e) => return fail(&mut rec, e),
    };
    // continue from a restart file: the solver's state, the body's and the step count
    let mut steps = 0usize;
    // the time step the run had come to (files from before it was kept have none)
    let mut came_to = None;
    if let Some(path) = &restart.resume {
        let (info, mut r) = match crate::run::open_resume(path) {
            Ok(x) => x,
            Err(e) => return fail(&mut rec, e),
        };
        came_to = r.f64("run/dt").ok().filter(|dt| dt.is_finite() && *dt > 0.0);
        let loaded = if r.str("run/solver").as_deref() != Ok("fv") {
            Err(fluidcraft_case::CheckpointError::Mismatch("the restart file is not of a finite-volume run".into()))
        } else {
            r.scope("flow", |r| solver.load(r))
                .and_then(|_| match body.as_mut() {
                    Some(b) if r.has("body/time") => r.object("body", b),
                    Some(_) => Err(fluidcraft_case::CheckpointError::Mismatch("the restart file has no free body; this case has one".into())),
                    None => Ok(()),
                })
                .and_then(|_| match mooring.as_mut() {
                    Some(m) => m.load(&mut r).map(|note| note.into_iter().for_each(|n| sink(RunEvent::Note(n)))),
                    None => Ok(()),
                })
                .and_then(|_| match particles.as_mut() {
                    Some(p) => p.load(&mut r).map(|note| note.into_iter().for_each(|n| sink(RunEvent::Note(n)))),
                    None => Ok(()),
                })
        };
        if let Err(e) = loaded {
            return fail(&mut rec, crate::run::cannot_continue(path, &e));
        }
        for n in solver.take_load_notes() {
            sink(RunEvent::Note(n));
        }
        steps = info.step as usize;
        if let Some(p) = panels.as_mut() {
            p.resumed_from(path, info.time);
        }
        let mut gap = None;
        if let Some((w, _)) = rec.as_mut() {
            w.manifest.resumed_from = Some(path.display().to_string());
            // the body's motion up to the restart, from the run folder the restart file is in
            // (<run>/restart/<file>), so body.csv covers the whole drop
            if body.is_some() {
                let run = path.parent().filter(|d| d.file_name().is_some_and(|n| n == "restart")).and_then(std::path::Path::parent).filter(|d| d.join("run.json").is_file());
                let earlier = run.and_then(|d| fluidcraft_case::results::read_body(d).ok()).unwrap_or_default();
                let tol = 1e-9 * info.time.abs().max(1.0);
                let kept: Vec<&(f64, fluidcraft_case::motion::RigidBodyState)> = earlier.iter().filter(|(t, _)| *t <= info.time + tol).collect();
                for (t, b) in &kept {
                    let r = w.body_state(*t, b);
                    written(w, "body.csv", r, sink);
                }
                // the earlier motion should reach the restart, one time step apart
                let step = kept.len().checked_sub(2).map(|i| kept[i + 1].0 - kept[i].0);
                gap = match (kept.last().map(|(t, _)| *t), step) {
                    (None, _) if info.time > tol => Some(format!(
                        "the body's motion before the restart was not found (body.csv in the run folder of {}): body.csv starts at t = {:.4} s",
                        path.display(),
                        info.time
                    )),
                    (Some(last), Some(dt)) if info.time - last > 1.5 * dt => {
                        Some(format!("the body's motion before the restart ends at t = {last:.4} s, not at the restart (t = {:.4} s): body.csv misses what came between", info.time))
                    }
                    _ => None,
                };
            }
        }
        let at = if case.solver.method.run_kind() == fluidcraft::case::RunKind::Steady {
            format!("iteration {}", info.step)
        } else {
            format!("step {} (t = {:.4} s)", info.step, info.time)
        };
        sink(RunEvent::Note(format!("continued from {} at {at}", path.display())));
        if let Some(g) = gap {
            sink(RunEvent::Note(g));
        }
    }
    if let (Some(m), Some(b)) = (mooring.as_mut(), body.as_mut()) {
        sink(RunEvent::Note(m.start(b, restart.resume.is_some())));
    }
    let steps0 = steps;
    let mut autosave = fluidcraft_case::restart::Autosave::new(if rec.is_some() { restart.autosave } else { fluidcraft_case::restart::AutosaveSettings::OFF }, steps as u64);
    let save_restart = |rec: &mut Option<(RunWriter, SaveFieldsSettings)>, solver: &dyn Solver, beside: Beside, steps: usize, dt: f64| {
        if let Some((w, _)) = rec.as_mut() {
            if let Err(e) = w.save_restart(steps as u64, solver.time(), restart_writer(solver, beside, steps, dt), restart.autosave.keep) {
                sink(RunEvent::Note(format!("could not save the restart file: {e}")));
            }
        }
    };
    let mut snaps = Snapshots::new(crate::fields::fv_reference(case, part_box));
    let mut sent = Sent::now(0, solver.time());
    let phys = case.setup.regions.get(0).and_then(|r| case.setup.physics.by_name(&r.physics));
    let free_surface = phys.is_some_and(|p| matches!(p.phases, Phases::FreeSurface { .. }));
    let transient = phys.is_some_and(|p| p.time == Time::Transient);
    snaps.steady = !transient;
    // the Eulerian model's time step follows its Courant number every step unless you set one
    let eulerian = phys.is_some_and(|p| p.eulerian.is_some());
    let ctx = context(case, part_box);
    // the time step you set
    let user_dt = phys.filter(|p| p.time_step.locked && p.time_step.value > 0.0).map(|p| p.time_step.value);
    // the density-based solver keeps its own time stepping
    let density = matches!(case.solver.method, fluidcraft::case::SolverMethod::FvDensity { .. });
    let stepping = phys.map_or(TimeStepping::Fixed, |p| p.stepping());
    let varies = transient && !density && phys.is_some_and(|p| p.time_step_varies());
    // A free-surface run picks its time step from its own Courant limits every step; adaptive
    // time steps of any other run in time follow the Courant numbers of each step.
    let auto_dt = (free_surface && varies) || (eulerian && transient && user_dt.is_none());
    let adaptive = transient && !free_surface && varies && !auto_dt;
    // Without a time step of yours, a run in time without a free surface picks one and says so
    // (the session keeps it as the physics' automatic time step): an LES or DES by its own rule
    // (the solver's), a sliding mesh 1° of its rotor a step, any other run Courant number 1 on
    // its cell smallest along the flow; with far-field noise also short enough for its highest
    // frequency (automatic_time_step).
    let noise_dt = fluidcraft_acoustics::farfield::auto_time_step(case.setup.acoustics.as_ref());
    let picked = match phys {
        Some(p) if transient && !free_surface && !eulerian && !density && user_dt.is_none() => automatic_time_step(&case.setup, p, solver.max_dt(), along),
        _ => None,
    };
    let mut dt = if free_surface || eulerian {
        user_dt.or(solver.max_dt()).unwrap_or(1e-3)
    } else if transient {
        user_dt.or(picked.as_ref().map(|r| r.value)).or(match (solver.max_dt(), noise_dt) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        })
        .unwrap_or(1e-3)
    } else {
        1.0
    };
    match picked {
        Some(r) => sink(RunEvent::TimeStep(r)),
        None if transient && !free_surface && !eulerian && !density && user_dt.is_none() => {
            sink(RunEvent::Note(format!("neither an inflow nor a starting velocity gives the flow a speed to pick the time step from: time steps of {dt} s; set the time step of the physics")))
        }
        None => {}
    }
    // a run that goes on from a restart file takes the time step it had come to where it chooses it itself, not the
    // one it began with: one that follows the flow, and the density-based solver's, from the state it started in
    if let Some(it) = came_to.filter(|_| adaptive || transient && density && user_dt.is_none()) {
        dt = it;
    }
    let dt0 = dt;
    // with FSI, a time step takes one outer iteration per coupling iteration (otherwise the
    // inner iterations its criteria allow)
    let fsi_outer = case.setup.fsi.iter().next().map(|c| c.outer_iterations());
    // one flow-through: the domain length over the inlet speed (steady runs have none)
    let pass = match part_box {
        Some((lo, hi)) if transient => fv_flow_through_time([0, 1, 2].map(|i| hi[i] - lo[i]), ctx.speed),
        _ => f64::INFINITY,
    };
    // a steady run counts iterations: physical-time and flow-through criteria do not apply to
    // it, residual limits only to it
    let kind = if transient { RunKind::Transient } else { RunKind::Steady };
    stopping = applicable(&stopping, kind);
    // without a step or wall-clock limit a steady run stops at a safety limit (case.check says so)
    let capped = |s: &ObjectList<StopCriterion>| kind == RunKind::Steady && !limits_run(s, kind);
    // with a time step that varies, only a step limit is known in steps
    let steps_only = |s: &ObjectList<StopCriterion>| s.iter().filter(|c| matches!(c.kind, StopKind::Steps { .. })).cloned().collect::<ObjectList<StopCriterion>>();
    // the step a stretch of the run that starts at `from` ends at: where the criteria end it
    // (with the safety limit counted from its start), or its own end (Step)
    let limit = |budget: Budget, from: usize, s: &ObjectList<StopCriterion>| {
        let known = if varies { step_limit(&steps_only(s), dt0, pass) } else { step_limit(s, dt0, pass) };
        budget.end(from, if budget.criteria() { known.or(capped(s).then_some(from + STEADY_ITERATION_CAP)) } else { None })
    };
    let mut budget = restart.budget;
    let mut from = steps0;
    let mut total = limit(budget, from, &stopping);
    if capped(&stopping) && budget.criteria() {
        sink(RunEvent::Note(format!("no stopping criterion limits the iterations: the run stops after {STEADY_ITERATION_CAP} at the latest")));
    }
    if transient && fsi_outer.is_none() && !stopping.iter().any(|c| c.enabled && matches!(c.kind, StopKind::MaxInnerIterations { .. })) {
        sink(RunEvent::Note(format!("no criterion limits the inner iterations of a time step: each takes {MAX_INNER_ITERATIONS} at the most")));
    }
    // (read back with [`cells_of`], [`steady_of`] and [`notes_of`])
    let mut summary = format!(
        "{}; {cells} cells; {}",
        solver.name(),
        match (transient, varies || auto_dt) {
            (true, true) => format!("adaptive time step, first {dt:.3e} s"),
            (true, false) => format!("time step {dt:.3e} s"),
            _ => "steady".into(),
        }
    );
    // what the set-up and the physics zones found when they were built (a still wall in a
    // rotating zone, a coarse propeller disk)
    let built = solver.warnings();
    for n in notes.iter().chain(&built) {
        summary.push_str(&format!("; warning: {n}"));
    }
    let device = match solver.device_label() {
        Some(d) => d.as_str().to_owned(),
        None => match fluidcraft_fv::solve::arith() {
            fluidcraft_fv::solve::Arith::Mixed => "CPU, mixed precision",
            fluidcraft_fv::solve::Arith::Double => "CPU, double precision",
        }
        .to_owned(),
    };
    let device = device.as_str();
    sink(RunEvent::Ready { summary: summary.clone(), device: device.into(), total, ctx, precursor: false, from });
    if let Some((w, _)) = rec.as_mut() {
        w.manifest.summary = summary;
        w.manifest.device = device.into();
        let r = w.write_manifest();
        written(w, "run.json", r, sink);
    }

    let (mut specs, mut probes, mut surface_specs) = report_specs(&reports);
    // the probes and loads samples.csv has columns for, as the run started
    let columns = (probes.clone(), surface_specs.clone());
    // the case the reports are taken on: the run's, with its derived parts and field functions as
    // they are now
    let mut on = case.clone();
    // reports on named surfaces: from the solver's loads on each wall surface
    if !surface_specs.is_empty() {
        let walls: Vec<String> = solver.surface_loads().into_iter().map(|l| l.surface).collect();
        for n in crate::run::surface_notes(&reports, Some(&walls)) {
            sink(RunEvent::Note(n));
        }
    }
    // surface statistics and pressure drops: on boundary faces and derived parts
    let mut stats = crate::surface_reports::Recorder::new(case, &reports, ctx.rho);
    // far-field noise: the flow on the case's acoustic source surfaces, every few steps of a
    // transient run, in the run folder
    let mut noise = match rec.as_ref() {
        Some((w, _)) if transient => {
            let moving_surfaces = moving.as_deref().and_then(|m| case.setup.bodies.by_name(m)).map(|b| b.surfaces.clone()).unwrap_or_default();
            fluidcraft_acoustics::recorder::Recorder::new(&case.setup, &w.dir, dt, &moving_surfaces)
        }
        Some(_) if case.setup.acoustics.as_ref().is_some_and(|a| !a.sources.is_empty()) => {
            sink(RunEvent::Note("far-field noise is not recorded: it needs a transient run".into()));
            None
        }
        _ => None,
    };
    let writes_courant = writes_courant(case);
    // a run that goes on begins with the values of the one it goes on from
    let earlier = restart.earlier.as_deref().cloned().map(|e| e.up_to(steps0)).unwrap_or_default();
    let judged = earlier.judged();
    let mut samples: Vec<Sample> = earlier.samples.clone();
    if !samples.is_empty() {
        if let Some((w, _)) = rec.as_mut() {
            earlier.write(w, &columns, writes_courant, sink);
            crate::surface_reports::rewrite_values(w, &reports, &columns, stats.as_ref(), &samples, sink);
        }
        sink(RunEvent::Earlier(Arc::new(earlier)));
    }
    // the latest residuals, and how a steady run's residual limit reads them: as the case's
    // residual plot shows them (it may change while the run goes)
    let mut latest: Option<ResidualRow> = None;
    // a run continued from a restart file goes on with its earlier run's scales
    let mut first = restart.resume.as_deref().map_or_else(Normaliser::default, Normaliser::resumed);
    let mut read = case.residual_normalisation();
    let mut saves = FieldSaves::new(rec.as_ref().map_or(SaveFieldsSettings::OFF, |r| r.1), steps0 as u64, solver.time());
    // the pictures the scenes save as the run goes (Save a picture every), drawn on a thread of
    // their own into the run folder
    let mut pictures = rec.as_ref().map(|(w, _)| crate::hardcopy::Pictures::new(Arc::new(case.clone()), &w.dir, steps0 as u64, solver.time()));
    // wall-clock seconds the run went in its earlier stretches: a wall-clock limit counts them all
    let mut wall = 0.0;
    // what the end of a stretch already told (the physics zones' warnings)
    let mut told = built.clone();
    // the step of the newest restart file this run saved
    let mut restart_at = steps0;
    // the numerics the solver runs with (Solver > Numerics; they may change while it goes)
    let mut numerics = case.solver.numerics.clone();
    // the stopping criteria met at the latest check, for the tree's ticks
    let mut met: Vec<String> = vec![];
    // the time step of the latest step, for where the Courant number is largest at the end
    let mut last_dt = 0.0;
    // the points the mean wind is measured at, when the run is asked to
    let mut wind: Option<FvWind> = None;
    // the run goes in stretches: until its stopping criteria (or a Step's steps) end it, then it
    // keeps its solution and waits; More takes it on from where it is
    loop {
        let started = Instant::now();
        let mut pace = Pace::new();
        let (stopped, reason) = 'run: loop {
            loop {
                match rx.try_recv() {
                    Err(TryRecvError::Empty) => break,
                    Err(TryRecvError::Disconnected) => break 'run (true, "stopped by the user".to_string()),
                    Ok(r) => match answer(r, &mut snaps, solver.as_ref(), steps, sink) {
                        Some(RunRequest::Stop) => break 'run (true, "stopped by the user".to_string()),
                        Some(RunRequest::Criteria(s, r)) => {
                            let others = r != reports;
                            (stopping, reports) = (applicable(&s, kind), r);
                            // reports added or changed while the run goes: sampled from the next step
                            (specs, probes, surface_specs) = report_specs(&reports);
                            let changed = crate::surface_reports::Recorder::follow(&mut stats, &on, &reports, ctx.rho, &mut samples);
                            if let Some((w, _)) = rec.as_mut().filter(|_| others || changed) {
                                crate::surface_reports::rewrite_values(w, &reports, &columns, stats.as_ref(), &samples, sink);
                            }
                            total = limit(budget, from, &stopping);
                            sink(RunEvent::Limit(with_the_wind(total, budget, wind.as_ref())));
                            sink(RunEvent::Reports(if changed { samples.clone() } else { vec![] }));
                        }
                        Some(RunRequest::ReportsOn(now)) => on = now.in_run(case),
                        Some(RunRequest::Scenes(s)) => {
                            if let Some(p) = pictures.as_mut() {
                                p.set_scenes(&s, steps as u64, solver.time());
                            }
                            if let Some(l) = live.as_mut() {
                                *l = s;
                            }
                        }
                        Some(RunRequest::Numerics(n)) => take_numerics(solver.as_mut(), &mut numerics, n, case, steps, sink),
                        Some(RunRequest::Normalisation(n)) => read = n,
                        Some(RunRequest::MeasureWind(points)) => {
                            wind = Some(FvWind::new(points, !transient, has_energy(solver.fields()), total, steps, solver.time()));
                            sink(RunEvent::Limit(with_the_wind(total, budget, wind.as_ref())));
                        }
                        _ => {}
                    },
                }
            }
            let (mut ends, mut out_of_time) = (None, false);
            // (what the run it goes on from came to ends no run before its first step)
            if let Some(last) = samples.last().filter(|_| budget.criteria() && steps > steps0) {
                // the latest residuals as the residual plot shows them, for a steady run's
                // residual limit
                let shown = latest.as_ref().map(|r| r.shown(read)).unwrap_or_default();
                let residuals = if transient { &[][..] } else { &shown[..] };
                let wall = wall + started.elapsed().as_secs_f64();
                let since = samples.get(judged..).unwrap_or_default();
                let p = StopProgress { step: steps, time: last.time, wall, dt: dt0, dt_varies: varies, pass_time: pass, samples: since, reports: &reports, ctx, residuals };
                let now = fluidcraft::case::met_now(&stopping, &p);
                if now != met {
                    sink(RunEvent::Met(now.clone()));
                    met = now;
                }
                ends = should_stop(&stopping, &p);
                out_of_time = stopping.iter().any(|c| c.enabled && c.logic == Logic::Or && matches!(c.kind, StopKind::WallTime { .. }) && c.met(&p));
            }
            if ends.is_none() && total.is_some_and(|t| steps >= t) {
                let own = budget.end(from, None).is_some_and(|e| steps >= e);
                ends = Some(if own {
                    budget.reason(if transient { "time step" } else { "iteration" })
                } else if capped(&stopping) {
                    format!("safety limit of {STEADY_ITERATION_CAP} iterations (no stopping criterion limits the run)")
                } else {
                    "step limit".into()
                });
            }
            // a steady run that measures the wind goes on until its mean holds still, but not past a limit on the time
            if let Some(w) = wind.as_mut().filter(|_| budget.criteria() && !out_of_time) {
                let before = w.ended();
                if let Some(why) = before.clone().or(ends.take()) {
                    ends = w.over(steps, why);
                    if before.is_none() && ends.is_none() {
                        sink(RunEvent::Limit(w.end(total)));
                    }
                }
            }
            if let Some(why) = ends {
                break (false, why);
            }
            // one step (a steady run's iteration) at a time, each sampled: the plots and the
            // stopping criteria see every one
            let step_dt = if auto_dt { solver.max_dt().unwrap_or(dt) } else { dt };
            let mut held = None;
            let mut bodies: Vec<&mut dyn MotionModel> = crate::mooring::coupled(&mut body, &mut mooring, &mut held);
            // a time step's inner iterations end at the criteria that say so (they may change while
            // the run goes); a steady run takes one iteration a step
            let (max_inner, inner_below) = if transient { inner_iterations(&stopping) } else { (1, 0.0) };
            // with FSI each outer iteration is a coupling iteration: the coupling says how many
            let max_inner = if transient { fsi_outer.unwrap_or(max_inner) } else { max_inner };
            if transient {
                solver.set_inner_tolerance(inner_below);
            }
            let info = match step_coupled(solver.as_mut(), &mut bodies, step_dt, max_inner, 1e-9) {
                Ok(i) => i,
                Err(e) => {
                    if let Some(f) = e.fix.clone() {
                        sink(RunEvent::Fix(f));
                    }
                    return fail(&mut rec, explain(e));
                }
            };
            steps += 1;
            last_dt = step_dt;
            if let Some(n) = solver.take_device_note() {
                sink(RunEvent::Note(n));
            }
            // the Courant numbers of the step (the largest from the solver's step when it gives no
            // mean); adaptive time steps follow those of the cells that limit a step
            let courant = if transient { solver.courant(step_dt).or(info.cfl_flow.map(|m| (m, f64::NAN))) } else { None };
            let limiting = if transient { solver.limiting_courant(step_dt) } else { None };
            if let (true, Some((max, mean))) = (adaptive, limiting.map(|l| (l.largest, l.mean)).or(courant)) {
                dt = stepping.next(step_dt, max, if mean.is_nan() { 0.0 } else { mean });
            }
            // the particles move with the flow (transient) or are tracked again (two-way coupling)
            if let Some(p) = particles.as_mut() {
                match p.after_step(solver.fields(), step_dt, solver.time()) {
                    Ok(true) => snaps.particles = p.latest(),
                    Ok(false) => {}
                    Err(e) => return fail(&mut rec, format!("particles: {e}")),
                }
                p.new_notes().into_iter().for_each(|n| sink(RunEvent::Note(n)));
            }
            // the body's motion, every step (body.csv)
            if let (Some(b), Some((w, _))) = (body.as_ref(), rec.as_mut()) {
                let r = w.body_state(b.time(), &b.committed().into());
                written(w, "body.csv", r, sink);
            }
            // and its mooring lines' tensions
            if let (Some(m), Some(b)) = (mooring.as_mut(), body.as_ref()) {
                m.record(b.time(), &b.committed()).into_iter().for_each(|n| sink(RunEvent::Note(n)));
            }
            // and the hull panel pressures, laid out at the first step in the body's own
            // coordinates (through its pose then)
            if let (Some(p), Some((w, _))) = (panels.as_mut(), rec.as_mut()) {
                let pose: Option<fluidcraft_case::motion::RigidBodyState> = body.as_ref().map(|b| b.committed().into());
                for n in p.record(solver.as_ref(), solver.time(), pose.as_ref(), w) {
                    sink(RunEvent::Note(n));
                }
            }
            // and the far-field noise's source surfaces, when a sample is due
            if let Some(a) = noise.as_mut() {
                for n in a.record(solver.fields(), solver.time()) {
                    sink(RunEvent::Note(n));
                }
            }
            let per_step = pace.step();
            let mlups = cells as f64 / per_step / 1e6;
            let status = StepStatus {
                seconds_per_step: per_step,
                time_step: transient.then_some(step_dt),
                courant_max: courant.map(|c| c.0),
                courant_mean: courant.map(|c| c.1).filter(|m| !m.is_nan()),
                courant_away_from_walls: limiting.map(|l| l.largest),
                interface_courant: info.cfl_iface.filter(|c| transient && c.is_finite()),
                inner_iterations: transient.then_some(info.outer_iters),
                max_inner_iterations: transient.then_some(max_inner),
                memory_bytes: pace.memory,
            };
            let f = solver.sample(&specs);
            let force = ["Fx", "Fy", "Fz"].map(|n| sampled(&f, n));
            let moment = ["Mx", "My", "Mz"].map(|n| sampled(&f, n));
            // the solver's forces on its wall surfaces, when a report takes them
            let loads = if surface_specs.is_empty() && !stats.as_ref().is_some_and(|s| s.needs_loads()) { vec![] } else { solver.surface_loads() };
            let (mut surface_stats, notes) = stats.as_mut().map(|s| s.sample(solver.fields(), &mut snaps, solver.time(), steps as u64, &loads)).unwrap_or_default();
            notes.into_iter().for_each(|n| sink(RunEvent::Note(n)));
            // what the run reads about itself
            surface_stats.extend(crate::surface_reports::system_values(&reports, |q| pace.read(q, cells, wall + started.elapsed().as_secs_f64())));
            let sample = Sample {
                step: steps,
                time: solver.time(),
                force,
                moment,
                cd: force[0] / (0.5 * ctx.rho * ctx.speed * ctx.speed * ctx.frontal_area),
                probes: probe_slots(&probes, &f),
                loads: load_slots(&surface_specs, &loads),
                courant: courant.map_or([f64::NAN; 2], |c| [c.0, c.1]),
                surface_stats,
            };
            samples.push(sample.clone());
            if let Some(w) = wind.as_mut() {
                w.follow(&mut snaps, solver.fields(), steps, solver.time(), false);
            }
            if let Some((w, save)) = rec.as_mut() {
                let r = w.sample(steps as u64, sample.time, &crate::surface_reports::line_of(&sample, &columns, writes_courant));
                written(w, "samples.csv", r, sink);
                crate::surface_reports::write_values(w, &reports, &columns, stats.as_ref(), &sample, sink);
                // one snapshot of the fields for a saved state and the pictures due at this step
                let save_now = saves.due(steps as u64, sample.time);
                let draw_now = pictures.as_ref().is_some_and(|p| p.due(steps as u64, sample.time));
                if save_now || draw_now {
                    let set = Arc::new(snaps.take(solver.fields(), sample.time, steps as u64));
                    if save_now {
                        // the fields only: restart files are what a run continues from
                        save_post(w, &set, save.keep, sink);
                        saves.saved(steps as u64, sample.time);
                    }
                    if let Some(p) = pictures.as_mut().filter(|_| draw_now) {
                        p.take(set, sink);
                    }
                }
                if let Some(p) = pictures.as_mut() {
                    p.collect(w, sink);
                }
            }
            if live.as_ref().is_some_and(|scenes| fields_due(scenes, steps, sample.time, &sent, true)) {
                sink(RunEvent::Fields(Arc::new(snaps.take(solver.fields(), sample.time, steps as u64))));
                sent = Sent::now(steps, sample.time);
            }
            // the residuals in each normalisation a residual plot can show
            latest = (!info.residuals.is_empty()).then(|| ResidualRow::scaled(steps, sample.time, info.residuals.clone(), &mut first, read));
            if let Some(row) = &latest {
                sink(RunEvent::Residuals(row.clone()));
                // kept with the run, so its residual plot shows them again after reopening
                if let Some((w, _)) = rec.as_mut() {
                    let r = w.residuals(&row.line());
                    written(w, "residuals.csv", r, sink);
                }
            }
            if autosave.due(steps as u64) {
                save_restart(&mut rec, solver.as_ref(), Beside { body: body.as_ref(), mooring: mooring.as_ref(), particles: particles.as_ref() }, steps, dt);
                autosave.saved(steps as u64);
                restart_at = steps;
            }
            sink(RunEvent::Sample { sample: Box::new(sample), mlups, status: Some(status) });
        };
        let took = started.elapsed().as_secs_f64();
        wall += took;
        // how fast it went, for the estimates of the next runs (one that fell back to the CPU went at both speeds)
        let on_gpu = device.starts_with("GPU");
        if on_gpu == solver.device_label().is_some_and(|d| d.starts_with("GPU")) {
            crate::cost::record(case, on_gpu, rayon::current_num_threads(), cells, steps - from, took);
        }
        // a steady run's particles go through the final flow; the results join the run folder
        if let Some(p) = particles.as_mut().filter(|_| steps > from) {
            match p.finish(solver.fields(), solver.time()) {
                Ok(r) => {
                    sink(RunEvent::Note(crate::particles::note(&r)));
                    if let Some((w, _)) = rec.as_ref() {
                        if let Err(e) = crate::particles::save(&w.dir.join(crate::particles::FILE), &r) {
                            sink(RunEvent::Note(format!("particles: {e}")));
                        }
                        // the DEM's history, one row per time step
                        if let Some(csv) = p.dem_csv() {
                            if let Err(e) = std::fs::write(w.dir.join(crate::particles::DEM_FILE), csv) {
                                sink(RunEvent::Note(format!("particles: writing {}: {e}", crate::particles::DEM_FILE)));
                            }
                        }
                    }
                    snaps.particles = Some(r);
                }
                Err(e) => sink(RunEvent::Note(format!("particles were not tracked: {e}"))),
            }
            p.new_notes().into_iter().for_each(|n| sink(RunEvent::Note(n)));
        }
        // a steady run's liquid film settles under the final flow and the droplets' rates
        if let Some(f) = film.as_ref().filter(|_| !transient && steps > from) {
            f.lock().settle();
        }
        if let Some(w) = wind.as_mut() {
            w.follow(&mut snaps, solver.fields(), steps, solver.time(), true);
            w.rest();
            w.mean().into_iter().for_each(|m| sink(RunEvent::Wind(Arc::new(m))));
        }
        // the final fields, for the scenes, the solution history and the advisor's checks of the
        // finished run (the wall y+ and the like), with a window or without one (an agent's
        // headless session has no live scenes, and its advice after the run needs them too)
        let last = Arc::new(snaps.take(solver.fields(), solver.time(), steps as u64));
        sink(RunEvent::Fields(last.clone()));
        let last = Some(last);
        // what the flow says at the end of a stretch that stepped (an initialised solution has
        // not flowed yet)
        let stepped = steps > from;
        // where the Courant number is largest in the flow it ended with
        if let Some(spot) = solver.courant_spot(last_dt).filter(|_| stepped && last_dt > 0.0) {
            sink(RunEvent::CourantSpot(spot));
        }
        // where that flow is wrong, which its answer has to say
        if stepped {
            let spot = solver.energy_spot();
            if let Some((w, _)) = rec.as_mut() {
                w.manifest.energy_spot = spot.clone();
            }
            sink(RunEvent::EnergySpot(spot));
        }
        let walls = if sea_mesh { WallMesh::Sea } else { WallMesh::of(case) };
        let y_note = if density { gas_wall_y_plus_note(solver.fields(), phys, walls) } else { wall_y_plus_note(solver.fields(), phys, walls) };
        if let Some(n) = y_note.filter(|_| stepped) {
            sink(RunEvent::Note(n));
        }
        if let Some(n) = laminar_wall_note(solver.fields()).filter(|_| stepped) {
            sink(RunEvent::Note(n));
        }
        if let Some(n) = roughness_note(solver.fields()).filter(|_| stepped) {
            sink(RunEvent::Note(n));
        }
        if let Some(n) = temperature_note(solver.fields()).filter(|_| stepped) {
            sink(RunEvent::Note(n));
        }
        // what the physics zones report: pressure drops, net drag and lift, rotor torque and power
        for n in solver.report_lines().into_iter().filter(|_| stepped) {
            sink(RunEvent::Note(n));
        }
        if let Some(st) = rec.as_ref().and_then(|(w, _)| fluidcraft_fsi::flow::read_record(&w.dir.join("fsi.csv"))) {
            sink(RunEvent::Note(st.describe()));
        }
        for n in mooring.as_mut().filter(|_| stepped).map(|m| m.notes()).unwrap_or_default() {
            sink(RunEvent::Note(n));
        }
        // what the physics zones found since the start (a fan beyond its curve)
        for n in solver.warnings().into_iter().filter(|w| !told.contains(w)).collect::<Vec<_>>() {
            told.push(n.clone());
            sink(RunEvent::Note(n));
        }
        if restart.autosave.enabled() && steps > restart_at {
            save_restart(&mut rec, solver.as_ref(), Beside { body: body.as_ref(), mooring: mooring.as_ref(), particles: particles.as_ref() }, steps, dt);
            restart_at = steps;
        }
        if let Some((w, _)) = rec.as_mut() {
            let r = w.save_state(steps as u64, solver.time(), &state_bytes(solver.as_ref()));
            written(w, "the solver's state", r, sink);
            if let Some(f) = &last {
                save_post(w, f, 0, sink);
                crate::fields::save_boundaries(w, f.step, &BoundaryValues::of(solver.fields(), solver.surface_loads()), sink);
            }
            if let Some(p) = pictures.as_mut() {
                p.flush(w, sink);
            }
            crate::run::close(w, if stopped { "stopped" } else { "finished" }, reason.clone(), sink);
        }
        let mixed = fluidcraft_fv::solve::take_mixed_stats();
        if mixed.solves > 0 {
            let all = mixed.iterations_32 + mixed.iterations_64;
            let mut note =
                format!("mixed precision: {} linear solves, {:.0}% of their {all} iterations in 32 bits", mixed.solves, 100.0 * mixed.iterations_32 as f64 / all.max(1) as f64);
            if mixed.fallbacks > 0 {
                note.push_str(&format!("; {} finished in 64 bits", mixed.fallbacks));
            }
            sink(RunEvent::Note(note));
        }
        rx.forget_stops();
        sink(RunEvent::Finished { stopped, reason });
        // keep the solution, answering requests, until the owner drops the run or asks it to go
        // on; a criterion that is met already keeps it where it is
        let (next, reply) = loop {
            let Ok(r) = rx.recv() else { return };
            match answer(r, &mut snaps, solver.as_ref(), steps, sink) {
                Some(RunRequest::Stop) => return,
                Some(RunRequest::Numerics(n)) => take_numerics(solver.as_mut(), &mut numerics, n, case, steps, sink),
                Some(RunRequest::ReportsOn(now)) => on = now.in_run(case),
                // the reports made or changed since it ended get their values from its solution, on
                // the latest sample
                Some(RunRequest::Criteria(_, r)) => {
                    let others = r != reports;
                    reports = r;
                    (specs, probes, surface_specs) = report_specs(&reports);
                    let changed = crate::surface_reports::Recorder::follow(&mut stats, &on, &reports, ctx.rho, &mut samples);
                    let slots = crate::surface_reports::slots(&reports);
                    let completed = samples.last_mut().filter(|s| slots.iter().flatten().any(|k| k.held(s).is_none())).map(|s| {
                        let loads = solver.surface_loads();
                        s.probes = probe_slots(&probes, &solver.sample(&specs));
                        s.loads = load_slots(&surface_specs, &loads);
                        if let (Some(r), Some(set)) = (stats.as_mut(), last.as_deref()) {
                            let (values, notes) = r.complete(&s.surface_stats, solver.fields(), set, &loads);
                            s.surface_stats.extend(values);
                            notes.into_iter().for_each(|n| sink(RunEvent::Note(n)));
                        }
                        let system = crate::surface_reports::system_values(&reports, |q| pace.read(q, cells, wall));
                        let new: Vec<(u64, f64)> = system.into_iter().filter(|(k, _)| !s.surface_stats.iter().any(|(x, _)| x == k)).collect();
                        s.surface_stats.extend(new);
                        s.clone()
                    });
                    if let Some((w, _)) = rec.as_mut().filter(|_| others || changed || completed.is_some()) {
                        crate::surface_reports::rewrite_values(w, &reports, &columns, stats.as_ref(), &samples, sink);
                    }
                    sink(RunEvent::Reports(if changed { samples.clone() } else { completed.into_iter().collect() }));
                }
                // how the residual plot scales the residuals comes with More
                Some(RunRequest::More(m)) => {
                    let More { budget, stopping: st, reports: re, scenes: sc, numerics: nu, normalisation: no, reply } = *m;
                    take_numerics(solver.as_mut(), &mut numerics, nu, case, steps, sink);
                    (stopping, reports, read) = (applicable(&st, kind), re, no);
                    (specs, probes, surface_specs) = report_specs(&reports);
                    crate::surface_reports::Recorder::follow(&mut stats, &on, &reports, ctx.rho, &mut samples);
                    if let Some(p) = pictures.as_mut() {
                        p.set_scenes(&sc, steps as u64, solver.time());
                    }
                    if let Some(l) = live.as_mut() {
                        *l = sc;
                    }
                    if let Some(last) = samples.last().filter(|_| budget.criteria()) {
                        let shown = latest.as_ref().map(|r| r.shown(read)).unwrap_or_default();
                        let residuals = if transient { &[][..] } else { &shown[..] };
                        let since = samples.get(judged..).unwrap_or_default();
                        let p = StopProgress { step: steps, time: last.time, wall, dt: dt0, dt_varies: varies, pass_time: pass, samples: since, reports: &reports, ctx, residuals };
                        if let Some(r) = should_stop(&stopping, &p) {
                            let _ = reply.send(Err(crate::run::met_already(&r)));
                            continue;
                        }
                    }
                    break (budget, reply);
                }
                _ => {}
            }
        };
        (budget, from) = (next, steps);
        total = limit(budget, from, &stopping);
        crate::run::reopen(rec.as_mut().map(|(w, _)| w), sink);
        let end = with_the_wind(total, budget, wind.as_ref());
        sink(RunEvent::Continued { total: end });
        let _ = reply.send(Ok(end));
    }
}

/// The step a run ends at, at the latest, when its criteria end it at `total`: what the mean wind takes comes after.
fn with_the_wind(total: Option<usize>, budget: Budget, wind: Option<&FvWind>) -> Option<usize> {
    wind.filter(|_| budget.criteria()).map_or(total, |w| w.end(total))
}

/// Numerics changed while the run goes (or waits): the solver takes them from its next step
/// (`steps` is the last one done), and the output window says so. Only the pressure-based solver
/// of one fluid phase has these numerics.
fn take_numerics(solver: &mut dyn Solver, now: &mut fluidcraft_case::numerics::FvNumerics, new: fluidcraft_case::numerics::FvNumerics, case: &Case, steps: usize, sink: &dyn Fn(RunEvent)) {
    if new == *now || case.numerics_refused().is_some() {
        return;
    }
    solver.set_numerics(&new);
    let shape = case.numerics_shape();
    let step = if shape.transient { "time step" } else { "iteration" };
    let what = new.describe(shape).unwrap_or_else(|| "all automatic".into());
    sink(RunEvent::Note(format!("numerics from {step} {}: {what}", steps + 1)));
    *now = new;
}

/// Whether a run on `cells` cells has the memory it takes, with `left` of it left: an error when
/// it could not run, and a line for the output when the disk would have to stand in for the memory
/// (many times slower). `(least, most)` is what it takes a cell ([`crate::cost::memory_per_cell`]):
/// it is refused by the least, and warned about by the most.
fn memory_note(cells: usize, (least, most): (u64, u64), left: Option<Left>) -> Result<Option<String>, String> {
    let Some(left) = left else { return Ok(None) };
    let n = cells as u64;
    let count = crate::meshcheck::count(cells);
    if left.fit(n * least) == Fit::No {
        let fits = crate::meshcheck::count((left.ram / most) as usize);
        return Err(format!(
            "a run on {count} cells needs at least {} of memory, and {} is left: use a coarser mesh (about {fits} cells fit), or close other programs",
            size(n * least),
            size(left.all)
        ));
    }
    Ok((left.fit(n * most) != Fit::Ram).then(|| {
        format!(
            "{count} cells may take {} of memory, and {} is free: the run gets many times slower when it does not fit. Close other programs, or use a coarser mesh",
            size(n * most),
            size(left.ram)
        )
    }))
}

/// A warning when the automated mesh puts the first cell outside the y+ range the wall
/// treatment is accurate in (low y+ on a mesh whose layers could not reach y+ 1), with what to
/// change. `None` without a RANS model (or a DES, whose RANS layer takes the same wall
/// treatment) or when the mesh fits.
fn plan_y_plus_note(y_plus: f64, phys: Option<&Continuum>) -> Option<String> {
    let p = phys.filter(|p| p.turbulence.uses_wall_treatment())?;
    let (lo, hi) = p.wall_treatment.y_plus_range();
    if (lo..=hi).contains(&y_plus) {
        return None;
    }
    let at = format!("the automated mesh puts the first cell at y+ {y_plus:.0}");
    Some(match p.wall_treatment {
        WallTreatment::LowYPlus => format!("{at}, too coarse for the low-y+ wall treatment (y+ below {hi}): choose all y+, or a smaller surface size"),
        WallTreatment::WallFunctions => format!("{at}, below what wall functions need (y+ {lo} to {hi}): choose all y+, or fewer prism layers"),
        WallTreatment::AllYPlus => format!("{at}, beyond the log layer: choose a smaller surface size"),
    })
}

/// What a mesh has along its walls, which decides what can be done about their y+.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum WallMesh {
    /// Prism layers, or whatever a mesh made elsewhere has.
    Layers,
    /// An automated mesh whose prism layers are switched off.
    Bare,
    /// The automated sea mesh of a ship or lifeboat case, which puts none on the hull.
    Sea,
}

impl WallMesh {
    /// The mesh the case runs on, when that is not a sea mesh.
    fn of(case: &Case) -> WallMesh {
        match case.active_mesh().map(|m| &m.kind) {
            Some(MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } }) if controls.no_prism_layers => WallMesh::Bare,
            _ => WallMesh::Layers,
        }
    }

    /// What to do about first cells that are too thick.
    fn thinner(self) -> &'static str {
        match self {
            WallMesh::Bare => "give the mesh prism layers",
            _ => "make the first prism layer thinner",
        }
    }
}

/// The wall y+ of the first cells at the end of a RANS run against the range its wall
/// treatment is accurate in, as a line for the output window: what to change when more than a
/// tenth of the wall falls outside it. `None` without a RANS model (or DES) or walls. The
/// automated sea mesh of a ship or lifeboat case has no prism layers on the hull, so the advice
/// there never asks for a thinner or thicker first layer: it says the mesh has none (the advisor's
/// `bp.mesh.prism_layers` says so before the run) and what to read from the run.
fn wall_y_plus_note(fields: &dyn FieldSource, phys: Option<&Continuum>, walls: WallMesh) -> Option<String> {
    let p = phys.filter(|p| p.turbulence.uses_wall_treatment())?;
    let v = fields.boundary_values(0, "Wall y+")?;
    // rough walls take their rough law at any y+ ([`roughness_note`])
    let rough = fields.boundary_values(0, "Roughness Reynolds number");
    let smooth = |b: usize| !rough.as_ref().is_some_and(|r| r.get(b).is_some_and(|k| *k > 0.0));
    // a wall on the sides of the region (the road under a car) has no layer to change
    let region_sides = region_side_faces(fields);
    let area = boundary_areas(fields);
    // the transition model resolves the laminar layer: low-y+ range whatever the treatment
    let transition = p.turbulence.resolves_transition();
    let (lo, hi) = if transition { WallTreatment::LowYPlus.y_plus_range() } else { p.wall_treatment.y_plus_range() };
    let wall = v.iter().enumerate().filter(|(b, _)| smooth(*b) && !region_sides.contains(b)).map(|(b, y)| (*y, area(b)));
    let y = fluidcraft_advisor::YPlus::by_area(wall, (lo, hi))?;
    let (above, below, median) = (100.0 * y.above, 100.0 * y.below, y.median);
    let what = format!("Wall y+ {} with {}", y.in_words(2), p.wall_treatment.label());
    // what the layer remedies of a mesh with prism layers become on a sea mesh without any
    let thinner = if walls == WallMesh::Sea { String::new() } else { format!(", or {}", walls.thinner()) };
    let advice = match p.wall_treatment {
        _ if transition && above > 10.0 => format!("{above:.0} % of the wall is above y+ {hi}: the transition model needs the first cell at y+ of about 1 to follow the laminar boundary layer, so {}", walls.thinner()),
        WallTreatment::LowYPlus if above > 10.0 => format!("{above:.0} % of the wall is above y+ {hi}, too coarse for low y+: choose the all-y+ wall treatment{thinner}"),
        WallTreatment::WallFunctions if below > 10.0 => {
            let thicker = if walls == WallMesh::Layers { ", or make the first prism layer thicker" } else { "" };
            format!("{below:.0} % of the wall is below y+ {lo}, in the buffer layer where wall functions are inaccurate: choose the all-y+ wall treatment{thicker}")
        }
        _ if above > 10.0 && walls == WallMesh::Sea => format!(
            "{above:.0} % of the wall is above y+ {hi}, beyond the log layer: the sea mesh puts no prism layers on the hull, so there is no first layer to make thinner; read pressure loads, motions and the wave pattern from this run, not friction"
        ),
        _ if above > 10.0 => format!("{above:.0} % of the wall is above y+ {hi}, beyond the log layer: {}", walls.thinner()),
        // Spalart–Allmaras' skin friction is 2–8 % high with the first cell at y+ 3–8 and 5 % at
        // y+ 10 (VALIDATION.md)
        _ if p.turbulence == Turbulence::SpalartAllmaras && (3.0..10.0).contains(&median) => {
            "the first cells sit low in the buffer layer, where Spalart–Allmaras gives skin friction up to 8 % high: make the first prism layer thinner (y+ ≤ 2) or thicker (y+ ≥ 10)".into()
        }
        _ => "fits the wall treatment".into(),
    };
    Some(format!("{what}: {advice}"))
}

/// The area of each boundary face of zone 0, in m² (1 for a mesh that has no faces to tell it): what a share of the wall goes by.
fn boundary_areas(fields: &dyn FieldSource) -> impl Fn(usize) -> f64 {
    let areas: Vec<f64> = match (!fields.zones().is_empty()).then(|| fields.mesh_view(0)) {
        Some(fluidcraft_case::field::MeshView::Poly { mesh, .. }) => mesh.face_areas()[mesh.n_internal_faces()..].iter().map(|s| fluidcraft_mesh::geom::norm(*s)).collect(),
        _ => vec![],
    };
    move |b| areas.get(b).copied().unwrap_or(1.0)
}

/// The boundary faces of zone 0 on the sides of the region, when there are other walls with a y+.
fn region_side_faces(fields: &dyn FieldSource) -> std::collections::HashSet<usize> {
    if fields.zones().is_empty() {
        return Default::default();
    }
    let fluidcraft_case::field::MeshView::Poly { mesh, .. } = fields.mesh_view(0) else { return Default::default() };
    let faces = |sides: bool| mesh.patches().iter().filter(move |p| p.name.starts_with("domain/") == sides).flat_map(|p| p.faces()).map(|f| f - mesh.n_internal_faces());
    let y = fields.boundary_values(0, "Wall y+");
    let wall = |b: usize| y.as_ref().and_then(|y| y.get(b)).is_some_and(|y| y.is_finite() && *y > 0.0);
    if faces(false).any(wall) {
        faces(true).collect()
    } else {
        Default::default()
    }
}

/// The wall y+ of the first cells at the end of a k-ω SST run on the density-based solver, as a
/// line for the output window. That solver has no wall functions, so its range is y+ up to 2
/// whatever the physics' wall treatment says. `None` without the model or walls.
fn gas_wall_y_plus_note(fields: &dyn FieldSource, phys: Option<&Continuum>, walls: WallMesh) -> Option<String> {
    phys.filter(|p| p.turbulence == Turbulence::KOmegaSst)?;
    let region_sides = region_side_faces(fields);
    let area = boundary_areas(fields);
    let y = fields.boundary_values(0, "Wall y+")?;
    let y = fluidcraft_advisor::YPlus::by_area(y.iter().enumerate().filter(|(b, _)| !region_sides.contains(b)).map(|(b, y)| (*y, area(b))), (0.0, 2.0))?;
    let above = 100.0 * y.above;
    let what = format!("Wall y+ {}", y.in_words(2));
    Some(if above > 10.0 {
        format!("{what}: {above:.0} % of the wall is above y+ 2, and the density-based solver's k-ω SST has no wall functions: {}", walls.thinner())
    } else {
        format!("{what}: fits the wall-resolved k-ω SST")
    })
}

/// A line when the run ended with a temperature nothing can have: below absolute zero, or no number at all. The flow can look sound all
/// the same, as it does not feel its temperature unless the density or the buoyancy follows it. `None` when all of them can be.
fn temperature_note(fields: &dyn FieldSource) -> Option<String> {
    (0..fields.zones().len()).find_map(|zone| {
        fields.names(zone).iter().filter(|f| f.unit == "K" && f.name.starts_with("Temperature")).find_map(|f| {
            let t = fields.cell_values(zone, &f.name)?;
            let bad = t.iter().filter(|t| t.is_nan() || **t < 0.0).count();
            // the coldest, or the first without a number
            let c = t.iter().position(|t| t.is_nan()).or_else(|| (0..t.len()).min_by(|&a, &b| t[a].total_cmp(&t[b]))).filter(|_| bad > 0)?;
            let place = match fields.mesh_view(zone) {
                fluidcraft_case::field::MeshView::Poly { mesh, .. } => mesh.cell_centres().get(c).map(|at| format!(" at {}", point(*at, "m", |x| format!("{x:.4}")))),
                _ => None,
            }
            .unwrap_or_default();
            let what = if t[c].is_nan() { "is no number".to_string() } else { format!("falls to {:.1}", In(t[c], "K")) };
            Some(format!(
                "{} {what}{place}, in {bad} of {} cells: nothing is colder than 0 K, so the heat of this run is wrong. Check that the temperatures you gave are in kelvin, that the walls do not take out more heat than the flow brings, and the mesh near that point",
                f.name,
                t.len()
            ))
        })
    })
}

/// The roughness Reynolds number k_s⁺ of the rough walls at the end of a run, as a line for the
/// output window: its range and regime, and a note when most rough faces stayed hydraulically
/// smooth (k_s⁺ below 2.25: the grains hide in the viscous sublayer). `None` without rough walls.
fn roughness_note(fields: &dyn FieldSource) -> Option<String> {
    use fluidcraft_case::roughness::{WallRoughness, KS_PLUS_SMOOTH};
    let v = fields.boundary_values(0, "Roughness Reynolds number")?;
    let mut k: Vec<f64> = v.iter().copied().filter(|x| x.is_finite() && *x > 0.0).collect();
    if k.is_empty() {
        return None;
    }
    k.sort_by(f64::total_cmp);
    let median = k[k.len() / 2];
    let smooth = 100.0 * k.iter().filter(|x| **x < KS_PLUS_SMOOTH).count() as f64 / k.len() as f64;
    let what = format!("Rough walls: k_s+ {:.1}–{:.1}, median {median:.1} ({})", k[0], k[k.len() - 1], WallRoughness::regime(median));
    Some(if smooth > 50.0 {
        format!("{what}: on {smooth:.0} % of the rough wall faces the roughness hides in the viscous sublayer (k_s+ below 2.25), so those walls are as good as smooth")
    } else {
        what
    })
}

/// Share of the wall whose boundary layer a transition model left laminar (intermittency below ½
/// in the wall cell), 0 to 1. `None` without a transition model.
pub fn laminar_wall_share(fields: &dyn FieldSource) -> Option<f64> {
    let (g, area) = (fields.boundary_values(0, "Intermittency")?, boundary_areas(fields));
    let on = |keep: &dyn Fn(f64) -> bool| g.iter().enumerate().filter(|(_, g)| g.is_finite() && keep(**g)).map(|(b, _)| area(b)).sum::<f64>();
    let wall = on(&|_| true);
    (wall > 0.0).then(|| on(&|g| g < 0.5) / wall)
}

/// How much of the wall a transition run found laminar, as a line for the output window, with
/// a hint when nearly none was (the fully turbulent model gives the same, faster).
fn laminar_wall_note(fields: &dyn FieldSource) -> Option<String> {
    let share = laminar_wall_share(fields)?;
    let what = format!("Laminar boundary layer on {:.0} % of the wall (intermittency below 0.5)", 100.0 * share);
    Some(if share < fluidcraft_case::regime::TURBULENT_BELOW_SHARE {
        format!("{what}: the boundary layers turn turbulent almost at once, so k-ω SST without the transition model gives the same result faster")
    } else {
        what
    })
}

/// The first body of the case as a 6-DOF model when it moves freely (mass, inertia, locked
/// motions from the case; gravity from the physics), starting from its [`start_pose`]: at the
/// launch hand-off when it has a ramp launch, else at its CG with its starting speed. A launch
/// that cannot be computed stops the run with its issues.
fn free_body(setup: &Setup, gravity: Option<[f64; 3]>, water_level: f64, hull: Option<&HullSurface>) -> Option<Result<(SixDof, StartPose), String>> {
    let b = setup.bodies.iter().next()?;
    let BodyMotion::Free { dofs: d } = b.motion else { return None };
    let sp = match start_pose(b, hull, water_level) {
        Ok(sp) => sp,
        Err(issues) => {
            let m: Vec<String> = issues.iter().map(|i| format!("{}: {}", i.node, i.message)).collect();
            return Some(Err(format!("the launch of \"{}\" could not be computed: {}", b.name, m.join("; "))));
        }
    };
    let g = gravity.unwrap_or([0.0; 3]);
    let six = SixDof::new(b.mass, Mat3::diag(v3(b.inertia[0], b.inertia[1], b.inertia[2])), Kinematics::from(sp.state))
        .with_gravity(v3(g[0], g[1], g[2]))
        .with_dofs(Dofs { surge: d[0], sway: d[1], heave: d[2], roll: d[3], pitch: d[4], yaw: d[5] })
        .with_coupling(CouplingSettings::default());
    Some(Ok((six, sp)))
}

/// The case's part as a hull surface in metres, in the geometry's coordinates (the same as
/// the body's CG): the launch calculator takes the skid line and the lowest point from it.
fn hull_surface(case: &Case) -> Option<HullSurface> {
    let tris = fluidcraft::tunnel::read_part(&case.in_lab().tunnel_opts()).ok()?;
    let k = case.tunnel.scale;
    (!tris.is_empty()).then(|| HullSurface { triangles: tris.iter().map(|t| t.map(|p| v3(p[0] * k, p[1] * k, p[2] * k))).collect() })
}

/// Answer a request that does not change the run: a snapshot of the fields, VTK files of them
/// (one .vtu per zone, see [`crate::fields::write_vtk`]), and velocity-plane pictures, which only
/// lattice runs draw (refused with the reason). The rest are handed back.
fn answer(r: RunRequest, snaps: &mut Snapshots, solver: &dyn Solver, step: usize, sink: &dyn Fn(RunEvent)) -> Option<RunRequest> {
    const NO_PICTURE: &str = "velocity-plane pictures are drawn for lattice Boltzmann runs only: draw this finite-volume flow with scene.render and a scene name (the velocity-plane scenes work too), or write it for ParaView with export.vtk";
    let mut now = || snaps.take(solver.fields(), solver.time(), step as u64);
    match r {
        RunRequest::Fields { reply } => {
            let _ = reply.send(Ok(Arc::new(now())));
        }
        RunRequest::Vtk { path, reply } => {
            let _ = reply.send(crate::fields::write_vtk(&now(), &path));
        }
        RunRequest::ExportVtk(path) => sink(RunEvent::Exported(crate::fields::write_vtk(&now(), &path))),
        RunRequest::Slice { reply, .. } => {
            let _ = reply.send(Err(NO_PICTURE.into()));
        }
        other => return Some(other),
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::field::{CellType, FieldInfo, MeshView, ZoneInfo};
    use std::borrow::Cow;

    /// A run is refused only when even the least it takes is more than RAM and swap space
    /// together, and told of beforehand when the disk would have to help.
    #[test]
    fn a_run_that_does_not_fit_in_memory_is_told_before_it_starts() {
        let gb = 1_000_000_000;
        let left = Some(Left { ram: 16 * gb, all: 20 * gb });
        let (pressure, density) = ((3_000, 4_900), (2_000, 3_800));
        assert_eq!(memory_note(3_000_000, pressure, left), Ok(None));
        let slow = memory_note(4_000_000, pressure, left).unwrap().unwrap();
        assert!(slow.contains("4.00 M cells") && slow.contains("19.6 GB") && slow.contains("16.0 GB is free"), "{slow}");
        assert_eq!(memory_note(4_000_000, density, left), Ok(None), "the density-based solver takes less");
        let refused = memory_note(7_000_000, pressure, left).unwrap_err();
        assert!(refused.contains("at least 21.0 GB") && refused.contains("20.0 GB is left") && refused.contains("about 3.27 M cells fit"), "{refused}");
        assert_eq!(memory_note(usize::MAX / 100_000, pressure, None), Ok(None), "a system that does not tell what is left");
    }

    /// "Check the mesh quality near this point" is no help without the point.
    #[test]
    fn an_error_says_where_it_went_wrong() {
        let e = SolverError {
            node: Some("solvers/solver".into()),
            position: Some([0.06, -1.2, 2.6]),
            hint: Some("check the mesh quality near this point".into()),
            ..SolverError::new("the flow diverged")
        };
        assert_eq!(explain(e.clone()), "the flow diverged at (0.060, -1.200, 2.600) m (at solvers/solver). check the mesh quality near this point");
        assert_eq!(explain(SolverError { position: None, hint: None, ..e }), "the flow diverged (at solvers/solver)");
    }

    #[test]
    fn a_runs_summary_is_read_back() {
        let steady = "Pressure-based solver; 136590 cells; steady; warning: a still wall; it moves in the case; warning: a coarse mesh";
        assert_eq!((cells_of(steady), steady_of(steady)), (Some(136590), true));
        assert_eq!(notes_of(steady).collect::<Vec<_>>(), ["a still wall; it moves in the case", "a coarse mesh"]);
        let in_time = "Pressure-based solver; 8 cells; time step 1.000e-3 s";
        assert_eq!((cells_of(in_time), steady_of(in_time), notes_of(in_time).count()), (Some(8), false, 0));
        assert_eq!((cells_of(""), steady_of(""), notes_of("").count()), (None, false, 0), "a lattice run says nothing of the kind");
    }

    /// A solver's fields with a "Wall y+" boundary field and nothing else.
    struct WallYPlus(Vec<f64>);

    impl FieldSource for WallYPlus {
        fn zones(&self) -> Vec<ZoneInfo> {
            Vec::new()
        }
        fn names(&self, _zone: usize) -> Vec<FieldInfo> {
            Vec::new()
        }
        fn cell_values(&self, _zone: usize, _name: &str) -> Option<Cow<'_, [f64]>> {
            None
        }
        fn cell_mask(&self, _zone: usize) -> Cow<'_, [CellType]> {
            Cow::Borrowed(&[])
        }
        fn mesh_view(&self, _zone: usize) -> MeshView<'_> {
            unimplemented!("the wall y+ note draws nothing")
        }
        fn boundary_values(&self, _zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
            (name == "Wall y+").then(|| Cow::Borrowed(&self.0[..]))
        }
    }

    /// A solver's fields with temperatures on a row of cells of 1 m, and nothing else.
    struct Temperatures(Vec<f64>, fluidcraft_mesh::PolyMesh);

    impl Temperatures {
        fn new(t: &[f64]) -> Temperatures {
            Temperatures(t.to_vec(), fluidcraft_mesh::block::BlockMesh::new([t.len(), 1, 1], [0.0; 3], [t.len() as f64, 1.0, 1.0]).build().unwrap())
        }
    }

    impl FieldSource for Temperatures {
        fn zones(&self) -> Vec<ZoneInfo> {
            vec![ZoneInfo { name: "Air".into(), cells: self.0.len() }]
        }
        fn names(&self, _zone: usize) -> Vec<FieldInfo> {
            let f = |name: &str, unit: &str| FieldInfo { name: name.into(), unit: unit.into(), components: 1 };
            vec![f("Pressure", "Pa"), f("Temperature", "K")]
        }
        fn cell_values(&self, _zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
            (name == "Temperature").then(|| Cow::Borrowed(&self.0[..]))
        }
        fn cell_mask(&self, _zone: usize) -> Cow<'_, [CellType]> {
            Cow::Borrowed(&[])
        }
        fn mesh_view(&self, _zone: usize) -> MeshView<'_> {
            MeshView::Poly { mesh: &self.1, transform: Default::default() }
        }
    }

    /// Nothing is colder than 0 K: a run that ends with such a temperature, or with one that is no number, says where.
    #[test]
    fn a_temperature_nothing_can_have_is_told() {
        assert_eq!(temperature_note(&Temperatures::new(&[293.15, 0.0, 800.0])), None);
        assert_eq!(temperature_note(&WallYPlus(vec![1.0])), None, "a run without temperatures");
        let n = temperature_note(&Temperatures::new(&[293.15, -4.0, -12.34, 300.0])).unwrap();
        assert!(n.starts_with("Temperature falls to -12.3 K at (2.5000, 0.5000, 0.5000) m, in 2 of 4 cells"), "{n}");
        let n = temperature_note(&Temperatures::new(&[293.15, f64::NAN, -5.0])).unwrap();
        assert!(n.starts_with("Temperature is no number at (1.5000, 0.5000, 0.5000) m, in 2 of 3 cells"), "{n}");
    }

    /// The flow goes along the thin cells at a wall, so they do not set the time step of a run in time, however thin they are. A jet that
    /// meets the floor head-on has them across its way.
    #[test]
    fn the_thin_cells_along_a_wall_do_not_set_the_time_step() {
        use fluidcraft_mesh::{block::BlockMesh, PatchKind};
        // 1 m by 1 m, 0.1 m along X, and the finer the nearer the floor
        let mesh = |finer: f64| BlockMesh::new_2d(10, 40, [0.0; 2], [1.0; 2], 0.1).grading([1.0, finer, 1.0]).side(2, "floor", PatchKind::Wall).build().unwrap();
        let down = [0.0, -1.0, 0.0];
        for (finer, times) in [(10.0, 1.5), (1e4, 100.0)] {
            let m = mesh(finer);
            let floor: Vec<usize> = m.patch("floor").unwrap().faces().collect();
            let height = |c: usize| m.cell_volumes()[c] / (0.1 * 0.1);
            let above = (0..m.n_cells()).filter(|&c| m.cell_centres()[c][1] > height(c).max(0.1)).map(height).fold(f64::INFINITY, f64::min);
            let (all, free) = (smallest_cell_along(&m, &[], down), smallest_cell_along(&m, &floor, down));
            assert!((all / height(0) - 1.0).abs() < 1e-9 && (free / above - 1.0).abs() < 1e-9, "{finer}: {all} {free}, {} {above}", height(0));
            assert!(free > times * all, "{finer}: {free} against {all}");
            // along the floor every cell is 0.1 m long
            assert!((smallest_cell_along(&m, &floor, [1.0, 0.0, 0.0]) - 0.1).abs() < 1e-12);
        }
        // where all cells are along walls, they count
        let gap = BlockMesh::new_2d(4, 3, [0.0; 2], [4.0, 0.3], 1.0).side(2, "floor", PatchKind::Wall).side(3, "roof", PatchKind::Wall).build().unwrap();
        let walls: Vec<usize> = gap.patches().iter().filter(|p| p.kind == PatchKind::Wall).flat_map(|p| p.faces()).collect();
        assert!((smallest_cell_along(&gap, &walls, down) - 0.1).abs() < 1e-12);
    }

    /// The time step looks along the flow: the way it starts, or at rest the way it blows in.
    #[test]
    fn the_time_step_looks_along_the_flow() {
        let mut case = Case::default();
        let mut look = |start: [f64; 3], inlet: [f64; 3]| {
            case.setup.physics.0[0].initial = Initial::Uniform { velocity: start };
            case.setup.regions.0[0].boundaries.0.iter_mut().find(|b| b.name == "Inlet").unwrap().kind = BoundaryKind::inlet(10.0, inlet);
            flow_direction(&case.setup, Some(&case.setup.physics.0[0]))
        };
        assert_eq!(look([0.0, 0.0, -3.0], [0.0, 2.0, 0.0]), [0.0, 0.0, -1.0]);
        assert_eq!(look([0.0; 3], [0.0, 2.0, 0.0]), [0.0, 1.0, 0.0]);
        assert_eq!(look([0.0; 3], [0.0; 3]), [1.0, 0.0, 0.0]);
    }

    /// A surface is a wall when its boundary is one that holds the fluid, whatever the mesh file calls it.
    #[test]
    fn the_walls_are_those_of_the_boundaries() {
        use fluidcraft_mesh::{block::BlockMesh, PatchKind};
        let m = BlockMesh::new([2, 2, 2], [0.0; 3], [1.0; 3])
            .side(0, "domain/x-", PatchKind::Wall)
            .side(4, "domain/z-", PatchKind::Patch)
            .side(5, "loose", PatchKind::Wall)
            .build()
            .unwrap();
        let mut case = Case::default();
        let region = &mut case.setup.regions.0[0];
        region.boundaries.0.iter_mut().find(|b| b.surfaces.iter().any(|s| s == "domain/z-")).unwrap().kind = BoundaryKind::Wall { slip: false };
        let on = |region: Option<&Region>| {
            let walls = wall_faces(&m, region);
            m.patches().iter().filter(|p| p.faces().all(|f| walls.contains(&f))).map(|p| p.name.clone()).collect::<Vec<_>>()
        };
        let named = on(Some(&*region));
        assert!(named.iter().any(|n| n == "domain/z-") && named.iter().any(|n| n == "loose") && !named.iter().any(|n| n == "domain/x-"), "{named:?}");
        assert_eq!(on(None), ["domain/x-", "loose"]);
    }

    /// A case whose physics runs k-ω SST with wall treatment `w`.
    fn case_with(w: WallTreatment) -> Case {
        let mut case = Case::default();
        let p = &mut case.setup.physics.0[0];
        p.turbulence = Turbulence::KOmegaSst;
        p.wall_treatment = w;
        case
    }

    /// A mesh from a file has sides with names of their own, so only the run sees which of them the water crosses, and
    /// whether a level lies outside the mesh. It says so in its notes, once for each side.
    #[test]
    fn a_free_surface_run_says_what_only_its_mesh_shows() {
        use fluidcraft_mesh::{block::BlockMesh, PatchKind};
        let mesh = || {
            let sides = [
                ("upstream", PatchKind::Patch),
                ("downstream", PatchKind::Patch),
                ("walls", PatchKind::Wall),
                ("walls", PatchKind::Wall),
                ("bottom", PatchKind::Wall),
                ("sky", PatchKind::Patch),
            ];
            sides.iter().enumerate().fold(BlockMesh::new([8, 2, 10], [0.0; 3], [4.0, 0.5, 1.0]), |b, (k, (name, kind))| b.side(k, name, *kind)).build().unwrap()
        };
        let mut setup: Setup = serde_json::from_value(serde_json::json!({
            "physics": [{"name": "Sea", "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air", "compressible_gas": false}, "time": "transient", "turbulence": "laminar",
                         "gravity": [0.0, 0.0, -9.80665], "initial": {"type": "calm_water", "level": 0.4}}],
            "regions": [{"name": "Tank", "physics": "Sea", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0}, "boundaries": [
                {"name": "In", "surfaces": ["upstream"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]},
                {"name": "Out", "surfaces": ["downstream"], "type": "outlet", "pressure": 0.0},
                {"name": "Walls", "surfaces": ["walls", "bottom"], "type": "wall", "slip": true},
                {"name": "Sky", "surfaces": ["sky"], "type": "outlet", "pressure": 0.0}]}],
        }))
        .unwrap();
        setup.mesh_surfaces = ["upstream", "downstream", "walls", "bottom", "sky"].map(String::from).to_vec();
        let mut case = Case { setup, ..Case::default() };
        let notes = |case: &Case| {
            let (run, names) = fluidcraft_fv::vof::case::free_surface_run(&case.setup, "Tank", mesh()).unwrap_or_else(|e| panic!("{}", explain(e)));
            free_surface_notes(case, &run, &names)
        };
        let n = notes(&case);
        assert!(
            n.len() == 2
                && n[0].starts_with("Water comes in over the whole height of inlet 'upstream'")
                && n[1].starts_with("The calm water at 0.4 m runs out through 'downstream'"),
            "{n:#?}"
        );
        let edit = |case: &mut Case, j: serde_json::Value| case.setup.apply(serde_json::from_value(j).unwrap()).unwrap();
        edit(&mut case, serde_json::json!({"command": "boundary.water_level", "region": "Tank", "name": "In", "level": 0.4}));
        edit(&mut case, serde_json::json!({"command": "boundary.set", "region": "Tank", "name": "Out", "kind": {"type": "calm_sea", "level": 0.4, "pressure": 0.0}}));
        // a stream of water and air: what is left is what a ship in it would make
        let n = notes(&case);
        assert!(n.len() == 1 && n[0].starts_with("Waves reflect from the open side 'downstream'") && n[0].contains("Add a damping zone"), "{n:#?}");
        edit(&mut case, serde_json::json!({"command": "physics.set", "name": "Sea", "initial": {"type": "calm_water", "level": 1.2}}));
        let n = notes(&case);
        assert!(n.iter().any(|n| n.contains("covers the whole mesh, whose top is at 1.000 m")), "{n:#?}");
    }

    /// Faces of a coarse sea mesh's hull (y+ in the thousands, some NaN where the gas is) and the
    /// note for each wall treatment: a mesh with prism layers is told to thin the first one, one
    /// with them switched off to have them back, and a sea mesh, which can have none, neither.
    #[test]
    fn the_wall_y_plus_note_asks_a_sea_mesh_for_no_prism_layer() {
        let y = WallYPlus(vec![3000.0, 2500.0, f64::NAN, 4000.0, 3500.0, 2800.0, f64::NAN, 3200.0, 3100.0, 120.0]);
        for w in [WallTreatment::AllYPlus, WallTreatment::WallFunctions] {
            let case = case_with(w);
            let phys = Some(&case.setup.physics.0[0]);
            let layered = wall_y_plus_note(&y, phys, WallMesh::Layers).unwrap();
            assert!(layered.starts_with("Wall y+ 120.00–4000.00") && layered.contains("above y+ 300") && layered.contains("make the first prism layer thinner"), "{w:?}: {layered}");
            // with the layers switched off there is no first one either
            let bare = wall_y_plus_note(&y, phys, WallMesh::Bare).unwrap();
            assert!(bare.contains("above y+ 300") && bare.ends_with("give the mesh prism layers"), "{w:?}: {bare}");
            let sea = wall_y_plus_note(&y, phys, WallMesh::Sea).unwrap();
            assert!(sea.starts_with("Wall y+ 120.00–4000.00") && sea.contains("88 % of the wall is above y+ 300"), "{w:?}: {sea}");
            assert!(sea.contains("no prism layers on the hull") && sea.contains("pressure loads") && !sea.contains("make the first prism layer"), "{w:?}: {sea}");
        }
        // the other remedies lose their prism-layer half on a sea mesh and keep the treatment's
        let low = case_with(WallTreatment::LowYPlus);
        let sea = wall_y_plus_note(&y, Some(&low.setup.physics.0[0]), WallMesh::Sea).unwrap();
        assert!(sea.contains("choose the all-y+ wall treatment") && !sea.contains("prism layer"), "{sea}");
        let thin = WallYPlus(vec![4.0, 6.0, 8.0, 9.0, 12.0, 15.0, 20.0, 25.0, 35.0, 40.0]);
        let wf = case_with(WallTreatment::WallFunctions);
        let layered = wall_y_plus_note(&thin, Some(&wf.setup.physics.0[0]), WallMesh::Layers).unwrap();
        assert!(layered.contains("make the first prism layer thicker"), "{layered}");
        for walls in [WallMesh::Sea, WallMesh::Bare] {
            let other = wall_y_plus_note(&thin, Some(&wf.setup.physics.0[0]), walls).unwrap();
            assert!(other.contains("choose the all-y+ wall treatment") && !other.contains("prism layer"), "{walls:?}: {other}");
        }
        // a mesh that fits has nothing to say about layers either way
        let fits = WallYPlus(vec![40.0, 50.0, 60.0]);
        for walls in [WallMesh::Layers, WallMesh::Bare, WallMesh::Sea] {
            assert!(wall_y_plus_note(&fits, Some(&wf.setup.physics.0[0]), walls).unwrap().ends_with("fits the wall treatment"));
        }
    }

    /// A field on the boundary faces of a mesh.
    struct OnMesh(&'static str, Vec<f64>, fluidcraft_mesh::PolyMesh);

    impl FieldSource for OnMesh {
        fn zones(&self) -> Vec<ZoneInfo> {
            vec![ZoneInfo { name: "Fluid".into(), cells: self.2.n_cells() }]
        }
        fn names(&self, _zone: usize) -> Vec<FieldInfo> {
            Vec::new()
        }
        fn cell_values(&self, _zone: usize, _name: &str) -> Option<Cow<'_, [f64]>> {
            None
        }
        fn cell_mask(&self, _zone: usize) -> Cow<'_, [CellType]> {
            Cow::Borrowed(&[])
        }
        fn mesh_view(&self, _zone: usize) -> MeshView<'_> {
            MeshView::Poly { mesh: &self.2, transform: Default::default() }
        }
        fn boundary_values(&self, _zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
            (name == self.0).then(|| Cow::Borrowed(&self.1[..]))
        }
    }

    impl OnMesh {
        /// A block with its sides named, and the field's value on some of them.
        fn block(cells: [usize; 3], size: [f64; 3], sides: [&str; 6], field: &'static str, on: &[(&str, f64)]) -> OnMesh {
            let mut b = fluidcraft_mesh::block::BlockMesh::new(cells, [0.0; 3], size);
            for (side, name) in b.sides.iter_mut().zip(sides) {
                side.0 = name.into();
            }
            let mesh = b.build().unwrap();
            let mut values = vec![f64::NAN; mesh.n_faces() - mesh.n_internal_faces()];
            for (name, value) in on {
                mesh.patch(name).unwrap().faces().for_each(|f| values[f - mesh.n_internal_faces()] = *value);
            }
            OnMesh(field, values, mesh)
        }
    }

    /// Where the layers of a wall end at another that has none, each of them has a strip of it, as far from it as the cell is
    /// wide: many, and next to nothing of the wall.
    #[test]
    fn strips_of_wall_count_for_their_area_and_not_for_their_number() {
        let case = case_with(WallTreatment::AllYPlus);
        let sides = ["Car/End", "domain/x+", "domain/y-", "domain/y+", "Car/Floor", "domain/z-"];
        // ten layers, a centimetre in all, on three square metres of floor
        let at = |field, end, floor| OnMesh::block([3, 1, 10], [3.0, 1.0, 0.01], sides, field, &[("Car/End", end), ("Car/Floor", floor)]);
        let y = at("Wall y+", 4000.0, 30.0);
        let (phys, walls) = (Some(&case.setup.physics.0[0]), WallMesh::of(&case));
        let note = wall_y_plus_note(&y, phys, walls).unwrap();
        assert!(note.starts_with("Wall y+ 30.00–30.00 over 98 % of the wall (median 30.00) with All y+") && note.ends_with("fits the wall treatment"), "{note}");
        let gas = gas_wall_y_plus_note(&y, phys, walls).unwrap();
        assert!(gas.contains("100 % of the wall is above y+ 2"), "{gas}");
        // the other way round the floor is what counts
        let coarse = wall_y_plus_note(&at("Wall y+", 30.0, 4000.0), phys, walls).unwrap();
        assert!(coarse.contains("100 % of the wall is above y+ 300"), "{coarse}");
        let laminar = laminar_wall_share(&at("Intermittency", 1.0, 0.1)).unwrap();
        assert!((laminar - 3.0 / 3.01).abs() < 1e-9, "{laminar}");
    }

    #[test]
    fn the_road_under_a_car_does_not_make_the_layers_on_the_car_too_thick() {
        let case = case_with(WallTreatment::AllYPlus);
        // y+ 60 on what lies below, and 100 000 on the road above it
        let note = |below: &str| {
            let sides = ["domain/x-", "domain/x+", "domain/y-", "domain/y+", below, "domain/z-"];
            let fields = OnMesh::block([3, 1, 2], [3.0, 1.0, 2.0], sides, "Wall y+", &[(below, 60.0), ("domain/z-", 1e5)]);
            let (phys, walls) = (Some(&case.setup.physics.0[0]), WallMesh::of(&case));
            (wall_y_plus_note(&fields, phys, walls).unwrap(), gas_wall_y_plus_note(&fields, phys, walls).unwrap())
        };
        let (all_y_plus, gas) = note("Car/Surface");
        assert!(all_y_plus.contains("60.00–60.00") && all_y_plus.ends_with("fits the wall treatment"), "{all_y_plus}");
        assert!(gas.contains("60.00–60.00"), "{gas}");
        // a channel's own floor and roof are its walls
        assert!(note("domain/z+").0.contains("50 % of the wall is above y+ 300"), "{}", note("domain/z+").0);
    }
}
