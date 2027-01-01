// SPDX-License-Identifier: AGPL-3.0-or-later
//! The free-surface solver behind the shared contracts of `fluidcraft-case`: the run engine,
//! Studio and the MCP server drive it through [`Solver`], draw it through [`FieldSource`] and
//! save it through [`Checkpointable`]. The time step is an explainable automatic value.

use super::inter::{Snapshot, StepReport, TwoPhase};
use crate::V3;
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::motion::{RigidBodyState, Transform};
use fluidcraft_case::solver::{
    BodyLoads, OuterInfo, ReportQuantity, ReportSpec, Residual, Sample, Solver, SolverError, StepInfo,
};
use fluidcraft_case::{CheckpointError, Checkpointable, Input, NodePath, Reader, Resolved, Writer};
use fluidcraft_mesh::geom::norm;
use std::borrow::Cow;

/// Limits of the automatic time step.
#[derive(Clone, Copy, Debug)]
pub struct TimeStepControl {
    /// Largest flow Courant number (cell outflow over cell volume per step).
    pub max_courant: f64,
    /// Largest Courant number at the free surface. The roadmap's rule: 0.25 during impact,
    /// 0.5 otherwise.
    pub max_interface_courant: f64,
    /// Largest time step in seconds.
    pub max_dt: f64,
    /// Largest growth factor from one step to the next (avoids jumps after a quiet phase).
    pub max_growth: f64,
    /// Automatic alpha sub-stepping: with more than 1 the flow step is set by the flow Courant
    /// number and the free-surface Courant limit is met by sub-stepping the α transport, up to
    /// this many sub-steps per flow step (N = ⌈interface Courant number / limit⌉ each step, see
    /// [`TwoPhase::auto_alpha_substeps`]). 1 (default): no sub-stepping, the free-surface
    /// Courant limit sets the time step as before; a fixed count is
    /// [`super::inter::Settings::alpha_substeps`].
    pub max_alpha_substeps: usize,
}

impl TimeStepControl {
    /// The most α sub-steps a flow step may take: the automatic cap, or the fixed count.
    pub fn substep_cap(&self, s: &TwoPhase) -> usize {
        if self.max_alpha_substeps > 1 {
            self.max_alpha_substeps
        } else {
            s.settings.alpha_substeps.max(1)
        }
    }
}

impl Default for TimeStepControl {
    fn default() -> Self {
        TimeStepControl {
            max_courant: 0.5,
            max_interface_courant: 0.25,
            max_dt: 1e-2,
            max_growth: 1.2,
            max_alpha_substeps: 1,
        }
    }
}

/// Smallest cell size: the cube root of the cell volume in 3D, the square root of the cell
/// area in 2D (one cell thick).
pub(crate) fn min_cell_size(s: &TwoPhase) -> f64 {
    let (lo, hi) = s.m.mesh.bounds();
    let vmin = s.m.mesh.cell_volumes().iter().cloned().fold(f64::INFINITY, f64::min);
    if s.dims == 2 {
        (vmin / (hi[2] - lo[2])).sqrt()
    } else {
        vmin.cbrt()
    }
}

/// The automatic time step for the next step, with the rule and inputs that produced it, so
/// "why is Δt 3e-5?" has an answer in the GUI. `previous` is the last step's size (None at
/// the start, when the fluid is at rest and the speed it will reach is estimated from a fall
/// over the domain height, √(2 g H)).
pub fn auto_time_step(s: &TwoPhase, c: &TimeStepControl, previous: Option<f64>) -> Resolved<f64> {
    let (co, ico) = s.courant(1.0);
    let mut candidates: Vec<(f64, &str)> = vec![(c.max_dt, "largest allowed time step")];
    if co > 0.0 {
        candidates.push((c.max_courant / co, "flow Courant number"));
    }
    if ico > 0.0 {
        // with alpha sub-stepping the interface moves in N steps: its limit is N times larger
        let cap = c.substep_cap(s) as f64;
        candidates.push((
            c.max_interface_courant * cap / ico,
            if cap > 1.0 { "free-surface Courant number (with alpha sub-steps)" } else { "free-surface Courant number" },
        ));
    }
    if let Some(dt) = s.capillary_time_step() {
        candidates.push((dt, "capillary time step of the surface tension (Brackbill et al. 1992)"));
    }
    if let Some(dt) = s.rotation.as_ref().and_then(|r| r.sliding_time_step()) {
        candidates.push((dt, "turn of the sliding zone, 1° per time step (0.5° to 2° recommended, ITTC 2014)"));
    }
    let mut start_speed = 0.0;
    match previous {
        Some(p) => candidates.push((p * c.max_growth, "growth limit from the previous step")),
        None => {
            let (lo, hi) = s.m.mesh.bounds();
            let g = s.gravity();
            let gn = norm(g);
            if gn > 0.0 {
                let height: f64 = (0..3).map(|i| (hi[i] - lo[i]) * g[i].abs() / gn).sum();
                start_speed = (2.0 * gn * height).sqrt();
                candidates.push((
                    c.max_interface_courant * min_cell_size(s) / start_speed,
                    "start-up estimate of the speed, √(2 g H)",
                ));
            }
        }
    }
    let (dt, limit) = candidates
        .into_iter()
        .fold((f64::INFINITY, ""), |a, b| if b.0 < a.0 { b } else { a });
    Resolved::auto(
        dt,
        "vof.dt.courant",
        format!(
            "Δt = min(Co_max / Co per second, Co_surface,max / Co_surface per second, Δt_max, {}·Δt_previous); now set by the {limit}",
            c.max_growth
        ),
        vec![
            Input::new("flow Courant limit", c.max_courant).at("solver/time step"),
            Input::new("free-surface Courant limit", c.max_interface_courant).at("solver/time step"),
            Input::new("largest number of alpha sub-steps", c.substep_cap(s)).at("solver/time step"),
            Input::new("largest time step", format!("{} s", c.max_dt)).at("solver/time step"),
            Input::new("flow Courant number per second", format!("{co:.4e} 1/s")),
            Input::new("free-surface Courant number per second", format!("{ico:.4e} 1/s")),
            Input::new("start-up speed estimate", format!("{start_speed:.3} m/s")),
        ],
    )
}

/// [`TwoPhase`] with an automatic or fixed time step, as a [`Solver`].
pub struct FreeSurfaceRun {
    pub solver: TwoPhase,
    pub control: TimeStepControl,
    /// The tree node of the physics ("physics/Water"), for the fixes of errors; empty when not set.
    pub physics_node: String,
    /// The time step of the next (or current) step and why it was chosen.
    pub dt: Resolved<f64>,
    pub last: StepReport,
    /// Wall patches whose force is reported as the body load (all walls when empty).
    pub body_patches: Vec<String>,
    /// Whole-domain rigid motion (MOT-04): the mesh follows body 0 of the states the run
    /// engine passes to `outer_iter`. None = fixed mesh.
    pub motion: Option<fluidcraft_motion::WholeDomainMotion>,
    /// With [`FreeSurfaceRun::with_body_morphing`]: how much of the body's rigid motion each
    /// mesh point takes (1 near the body, 0 at the far boundaries). None = the whole domain
    /// moves rigidly.
    pub morph_weights: Option<Vec<f64>>,
    /// Overset body mesh moving with the bodies (MOT-06): the background stays, the body mesh
    /// follows the states the run engine passes to `outer_iter`. None = no moving body mesh.
    pub overset: Option<Box<dyn crate::constraint::BodyMeshMotion>>,
    /// State at the start of the step, so every outer iteration redoes the step from it with
    /// the latest body pose (implicit fluid–body coupling).
    snapshot: Option<Snapshot>,
    outer: usize,
    /// Body pose of the latest outer iteration (moment reference point).
    body: Option<RigidBodyState>,
    /// Wave probes of the surface-height reports, by point (built on first use).
    probes: std::sync::Mutex<Vec<([u64; 3], super::waves::WaveProbe)>>,
    /// A rotating zone that turns as a sliding mesh ([`super::sliding`]): it turns at the start
    /// of every time step.
    pub sliding: Option<super::sliding::VofSliding>,
    /// What the rotating zones' checks found during the run, each once: (what, the words).
    told: Vec<(String, String)>,
    /// The run on the GPU ([`FreeSurfaceRun::use_gpu`]).
    #[cfg(feature = "gpu")]
    gpu: GpuLink,
}

/// The device side of a free-surface run on the GPU: every step runs on the device and the host's fields are read back at
/// its end, which is what scenes, reports, forces and restart files see.
#[cfg(feature = "gpu")]
#[derive(Default)]
struct GpuLink {
    dev: Option<crate::gpu::GpuTwoPhase>,
    /// The host's fields changed (a restart was loaded): the device takes them before the next step.
    stale: bool,
    adapter: String,
    mixed: bool,
    /// Why the GPU is not used (asked for, refused or lost), as the run says it.
    not_used: Option<String>,
    /// Told once to the run engine ([`Solver::take_device_note`]).
    fell_back: Option<String>,
}

impl FreeSurfaceRun {
    pub fn new(solver: TwoPhase, control: TimeStepControl) -> FreeSurfaceRun {
        let dt = auto_time_step(&solver, &control, None);
        FreeSurfaceRun {
            solver,
            control,
            physics_node: String::new(),
            dt,
            last: StepReport::default(),
            body_patches: Vec::new(),
            probes: Default::default(),
            motion: None,
            morph_weights: None,
            overset: None,
            snapshot: None,
            outer: 0,
            body: None,
            sliding: None,
            told: Vec::new(),
            #[cfg(feature = "gpu")]
            gpu: GpuLink::default(),
        }
    }

    /// Run the steps on the GPU (cargo feature `gpu`), the host's fields read back at the end of every step. `Err` says in
    /// plain words why the case stays on the CPU: what [`TwoPhase::gpu_blockers`] names, a moving mesh, an overset body mesh
    /// or a sliding zone (the device has no moving mesh), no adapter, no 64-bit floats, a software adapter unless
    /// `software_ok`, or a mesh that does not fit. Otherwise the adapter's name. `mixed` puts the pressure solves' multigrid
    /// cycle in 32-bit numbers.
    #[cfg(feature = "gpu")]
    pub fn use_gpu(&mut self, mixed: bool, software_ok: bool) -> Result<String, String> {
        let tried = (|| {
            let mut blockers = self.solver.gpu_blockers();
            if self.motion.is_some() {
                blockers.push("a body that moves the whole mesh".to_string());
            }
            if self.overset.is_some() {
                blockers.push("an overset body mesh".to_string());
            }
            if self.sliding.is_some() {
                blockers.push("a sliding zone".to_string());
            }
            if !blockers.is_empty() {
                return Err(format!("the GPU solver does not have: {}", blockers.join("; ")));
            }
            let ctx = crate::gpu::context().map_err(|e| format!("no GPU found ({e})"))?;
            if !software_ok && ctx.adapter_name.contains("Cpu") {
                return Err(format!("only a software adapter was found ({})", ctx.adapter_name));
            }
            if !ctx.supports(crate::gpu::Precision::F64) {
                return Err(format!("{} has no 64-bit floats in its shaders", ctx.adapter_name));
            }
            let options = crate::gpu::GpuTwoPhaseOptions { pressure: crate::gpu::DeviceMethod::amg(mixed), ..Default::default() };
            let g = crate::gpu::GpuTwoPhase::with_options(&ctx, &self.solver, crate::gpu::Precision::F64, options).map_err(|e| format!("the case does not go onto {} ({e})", ctx.adapter_name))?;
            Ok((ctx.adapter_name.clone(), g))
        })();
        match tried {
            Ok((name, g)) => {
                self.gpu = GpuLink { dev: Some(g), adapter: name.clone(), mixed, ..GpuLink::default() };
                Ok(name)
            }
            Err(why) => {
                self.gpu = GpuLink { not_used: Some(why.clone()), ..GpuLink::default() };
                Err(why)
            }
        }
    }

    /// One time step on the device, the host's fields read back; None when the run is on the CPU (or went back to it).
    #[cfg(feature = "gpu")]
    fn device_step(&mut self, dt: f64) -> Option<StepReport> {
        let stale = std::mem::take(&mut self.gpu.stale);
        let substeps = self.solver.settings.alpha_substeps;
        let g = self.gpu.dev.as_mut()?;
        let done = (|| {
            if stale {
                g.load(&self.solver)?;
            }
            g.settings.alpha_substeps = substeps;
            let r = g.try_step(dt)?;
            g.to_host(&mut self.solver)?;
            Ok::<StepReport, String>(r)
        })();
        match done {
            Ok(r) => Some(r),
            Err(e) => {
                // the host's fields are those of the last read-back
                let why = format!("a step failed on the GPU ({e})");
                self.gpu = GpuLink { fell_back: Some(why.clone()), not_used: Some(why), ..GpuLink::default() };
                None
            }
        }
    }

    /// Let the whole mesh follow body 0 (whole-domain rigid motion). `reference` is the body
    /// state at which the mesh was built; `patches` the hull's wall patches (their pressure
    /// force and moment are the body loads).
    /// The other walls stay where they are, see [`TwoPhase::set_moving_walls`].
    pub fn with_whole_domain_motion(mut self, reference: RigidBodyState, patches: Vec<String>) -> FreeSurfaceRun {
        self.solver.set_moving_walls(&patches);
        self.motion = Some(fluidcraft_motion::WholeDomainMotion::new(0, 0, reference));
        self.body_patches = patches;
        self.body = Some(reference);
        self
    }

    /// Let the mesh near body 0 follow it rigidly while the far boundaries stay where they are
    /// (a morphing mesh). Points within `inner` of the box round the body `patches` move with
    /// the body, points beyond `outer` stay, and those between take a smooth share of the
    /// motion. `reference` is the body state at which the mesh was built.
    ///
    /// Use this, not [`Self::with_whole_domain_motion`], for a body in a tank whose bottom or sides are
    /// near it, or that has an inlet and an outlet: they keep their places. When the whole mesh goes with
    /// the body, those walls do not draw the water along either ([`TwoPhase::set_moving_walls`]), but the
    /// part of the water that the mesh covers follows the body, and so the depth under it stays the same.
    pub fn with_body_morphing(
        mut self,
        reference: RigidBodyState,
        patches: Vec<String>,
        inner: f64,
        outer: f64,
    ) -> FreeSurfaceRun {
        let m = &self.solver.m.mesh;
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in m.patches().iter().filter(|p| patches.contains(&p.name)) {
            for f in p.faces() {
                for &q in m.face(f) {
                    let x = m.points()[q];
                    for i in 0..3 {
                        lo[i] = lo[i].min(x[i]);
                        hi[i] = hi[i].max(x[i]);
                    }
                }
            }
        }
        let weights = self
            .solver
            .reference_points()
            .iter()
            .map(|x| {
                let d = (0..3)
                    .map(|i| (lo[i] - x[i]).max(x[i] - hi[i]).max(0.0).powi(2))
                    .sum::<f64>()
                    .sqrt();
                let r = ((d - inner) / (outer - inner).max(1e-12)).clamp(0.0, 1.0);
                // smoothstep: no kink in the cell sizes where the blend starts or ends
                1.0 - r * r * (3.0 - 2.0 * r)
            })
            .collect();
        self.morph_weights = Some(weights);
        self.with_whole_domain_motion(reference, patches)
    }

    /// Body pose of the latest outer iteration (None before the first, or without a body).
    pub fn body_pose(&self) -> Option<RigidBodyState> {
        self.body
    }

    /// Change the body state at which the mesh was built (for example the hand-off pose of a
    /// launch). Sets the whole-domain motion's reference and the moment point together, so the
    /// loads before the first body update are taken about the right point. No-op without
    /// whole-domain motion.
    pub fn set_motion_reference(&mut self, reference: RigidBodyState) {
        if let Some(m) = self.motion.as_mut() {
            m.reference = reference;
            self.body = Some(reference);
        }
    }

    /// Let an overset body mesh follow the bodies (the solver's mesh must be the overset
    /// composite, with the constraint already set). `patches` are the hull's wall patches;
    /// `pose` the body state at the start.
    pub fn with_overset_motion(
        mut self,
        motion: Box<dyn crate::constraint::BodyMeshMotion>,
        pose: RigidBodyState,
        patches: Vec<String>,
    ) -> FreeSurfaceRun {
        self.solver.set_moving_walls(&patches);
        self.overset = Some(motion);
        self.body_patches = patches;
        self.body = Some(pose);
        self
    }

    /// Pressure and shear force and their moment about `centre` on the body patches (all
    /// walls when empty). S_f points out of the fluid, so this is the load on the body.
    pub fn wall_load(&self, centre: [f64; 3]) -> BodyLoads {
        let (mut f, mut mo) = ([0.0; 3], [0.0; 3]);
        for (x, fp, fv) in self.body_tractions(&self.body_patches) {
            let df = [fp[0] + fv[0], fp[1] + fv[1], fp[2] + fv[2]];
            let r = [x[0] - centre[0], x[1] - centre[1], x[2] - centre[2]];
            for i in 0..3 {
                f[i] += df[i];
            }
            mo[0] += r[1] * df[2] - r[2] * df[1];
            mo[1] += r[2] * df[0] - r[0] * df[2];
            mo[2] += r[0] * df[1] - r[1] * df[0];
        }
        BodyLoads { force: f, moment: mo }
    }

    /// Face loads (centre, pressure force, viscous force) on the wall patches in `patches`
    /// (all walls when empty); see [`TwoPhase::wall_tractions`].
    pub fn body_tractions(&self, patches: &[String]) -> Vec<(V3, V3, V3)> {
        let m = &self.solver.m;
        m.mesh
            .patches()
            .iter()
            .filter(|p| {
                if patches.is_empty() {
                    p.kind == fluidcraft_mesh::PatchKind::Wall
                } else {
                    patches.contains(&p.name)
                }
            })
            .flat_map(|p| self.solver.wall_tractions(&p.name))
            .collect()
    }

    /// Pressure and viscous force on the wall patches in `patches` (all walls when empty), as
    /// (pressure part, viscous part), N (per unit thickness on 2D meshes).
    pub fn wall_force_parts(&self, patches: &[String]) -> ([f64; 3], [f64; 3]) {
        let (mut fp, mut fv) = ([0.0; 3], [0.0; 3]);
        for (_, p, v) in self.body_tractions(patches) {
            for i in 0..3 {
                fp[i] += p[i];
                fv[i] += v[i];
            }
        }
        (fp, fv)
    }

    /// Update the automatic time step from the current flow (a locked user value stays).
    pub fn refresh_dt(&mut self) {
        let prev = self.last.dt;
        let auto = auto_time_step(&self.solver, &self.control, (prev > 0.0).then_some(prev));
        self.dt.refresh(auto);
    }

    /// The rotating zones' checks of the step just taken (the turn and the Courant number at a
    /// sliding interface, the free surface reaching a sliding interface or a frozen rotor), each
    /// kept the first time it is found ([`Solver::warnings`]).
    fn check_rotation(&mut self) {
        let s = &self.solver;
        let mut found: Vec<(String, String)> = Vec::new();
        if let Some(sl) = &self.sliding {
            found.extend(sl.check(s, self.last.dt, s.time));
        }
        if let Some(r) = &s.rotation {
            found.extend(r.check(s, s.time));
        }
        for (what, words) in found {
            if !self.told.iter().any(|(t, _)| *t == what) {
                self.told.push((what, words));
            }
        }
    }

    /// Pressure plus shear force on the wall patches in `patches` (all walls when empty), N
    /// per unit thickness on 2D meshes. S_f points out of the fluid, so this is the force on
    /// the body.
    pub fn wall_force(&self, patches: &[String]) -> [f64; 3] {
        let (p, v) = self.wall_force_parts(patches);
        [p[0] + v[0], p[1] + v[1], p[2] + v[2]]
    }
}

/// Write a field's cell and boundary values under `name`.
fn save_field(w: &mut Writer, name: &str, f: &crate::field::ScalarField) {
    w.f64s(name, &f.cells);
    w.f64s(&format!("{name}.boundary"), &f.boundary);
}

/// Read a field saved by [`save_field`]; the boundary values only when the checkpoint has them
/// (checkpoints from before 0.9 have cell values only; the boundaries are then rebuilt).
fn load_field(r: &Reader, name: &str, f: &mut crate::field::ScalarField) -> Result<(), CheckpointError> {
    r.f64s_into(name, &mut f.cells)?;
    let b = format!("{name}.boundary");
    if r.has(&b) {
        r.f64s_into(&b, &mut f.boundary)?;
    }
    Ok(())
}

/// Everything a free-surface run needs to continue exactly as if it had not stopped: the
/// fields with their boundary values, the face fluxes, the moved mesh and its face fluxes, the
/// turbulence model's fields and state, the mass-error monitor, the time step and the body
/// pose. Without motion, with whole-domain motion and with a moving overset body mesh (its
/// assembly is redone for the saved pose). The body's own motion state is saved by the motion
/// model (`SixDof`), next to this.
impl Checkpointable for FreeSurfaceRun {
    fn save(&self, w: &mut Writer) {
        let s = &self.solver;
        w.u64("cells", s.m.n_cells() as u64);
        w.f64("time", s.time);
        w.f64("dt", self.dt.value);
        w.u64("dt.auto", self.dt.is_auto() as u64);
        w.f64("last_dt", self.last.dt);
        save_field(w, "alpha", &s.alpha);
        save_field(w, "p_rgh", &s.p_rgh);
        // for readers that look at the fields without the case (Studio opening a restart
        // file): the densities and gravity that give the pressure from p_rgh
        w.f64("rho.liquid", s.settings.phases.rho_water);
        w.f64("rho.gas", s.settings.phases.rho_air);
        w.f64s("gravity", &s.settings.gravity);
        w.f64s("flux", &s.flux);
        for (i, u) in s.u.iter().enumerate() {
            save_field(w, &format!("u{i}"), u);
        }
        let (v0, out) = s.mass_monitor();
        w.f64("mass.volume0", v0);
        w.f64("mass.outflow", out);
        w.f64("mass.overset_correction", s.overset_volume_correction);
        w.f64("mass.zone_volume", s.zone_volume);
        if let Some(c) = &s.cavitation {
            w.f64s("cavitation.rate", &c.rate);
            w.f64("cavitation.transferred", c.transferred);
            w.f64("cavitation.clipped", c.clipped);
        }
        if let Some(h) = &s.heat {
            save_field(w, "heat.T", &h.t);
            w.f64("heat.boundary_heat", h.boundary_heat);
            w.f64("heat.convected_in", h.convected_in);
            w.f64("heat.energy0", h.energy0);
            if let Some(l) = &h.lee {
                w.f64s("lee.rate", &l.rate);
                w.f64s("lee.pending", &l.pending);
                w.f64("lee.evaporated", l.evaporated);
                w.f64("lee.condensed", l.condensed);
                w.f64("lee.transferred", l.transferred);
                w.f64("lee.clipped", l.clipped);
                w.f64("lee.vapour_outflow", l.vapour_outflow);
            }
        }
        if let Some(mp) = &s.multiphase {
            for (k, f) in mp.fractions.iter().enumerate() {
                save_field(w, &format!("multiphase.{k}"), f);
            }
            w.f64s("multiphase.clipped", &mp.clipped);
            w.f64s("multiphase.outflow", &mp.outflow);
            w.f64s("multiphase.volume0", &mp.volume0);
        }
        if let Some(p) = s.previous_level() {
            for (i, v) in p.u.iter().enumerate() {
                w.f64s(&format!("previous.u{i}"), v);
            }
            w.f64s("previous.flux", &p.flux);
            w.f64("previous.dt", p.dt);
        }
        if let Some(t) = &s.turbulence {
            for f in t.model.fields() {
                save_field(w, &format!("turbulence.{}", f.name), f);
            }
            w.f64s("turbulence.nut", t.nut());
            for (name, v) in t.model.state() {
                w.f64s(&format!("turbulence.state.{name}"), v);
            }
            t.save(w);
        }
        if let Some(z) = &s.zones {
            z.save(w);
        }
        if let Some(st) = s.scale.as_ref().and_then(|x| x.statistics.as_ref()) {
            st.save(w);
        }
        if self.motion.is_some() || self.overset.is_some() {
            let pts: Vec<f64> = s.m.mesh.points().iter().flatten().copied().collect();
            w.f64s("points", &pts);
            w.f64s("mesh_flux", &s.mesh_flux);
        }
        if let Some(b) = &self.body {
            w.object("body", b);
        }
        if let Some(sl) = &self.sliding {
            sl.save(s, w);
        }
    }

    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        #[cfg(feature = "gpu")]
        {
            self.gpu.stale = true;
        }
        if r.has("cells") && r.u64("cells")? as usize != self.solver.m.n_cells() {
            return Err(CheckpointError::Mismatch(format!(
                "the checkpoint is for a mesh of {} cells, this one has {}",
                r.u64("cells")?,
                self.solver.m.n_cells()
            )));
        }
        let moving = self.motion.is_some() || self.overset.is_some();
        if moving != r.has("points") {
            return Err(CheckpointError::Mismatch(if moving {
                "the checkpoint is of a run with a fixed mesh; this run moves the mesh with the body".into()
            } else {
                "the checkpoint is of a run whose mesh moves with the body; this run has a fixed mesh".into()
            }));
        }
        if r.has("body/pos") {
            let mut b = RigidBodyState::default();
            r.object("body", &mut b)?;
            self.body = Some(b);
        }
        // a sliding zone first turns to where it stood, so that the face data fit
        if let Some(sl) = self.sliding.as_mut() {
            sl.before_load(&mut self.solver, r)?;
        }
        let s = &mut self.solver;
        s.time = r.f64("time")?;
        if r.has("points") {
            let pts = r.f64s("points")?;
            if pts.len() != 3 * s.m.mesh.points().len() {
                return Err(CheckpointError::Mismatch(
                    "the checkpoint's mesh has another number of points".into(),
                ));
            }
            let points = pts.as_chunks::<3>().0.to_vec();
            if let (Some(o), Some(b)) = (self.overset.as_mut(), self.body) {
                // place the body mesh at the saved pose and redo the assembly for it
                s.constraint = None;
                let mv = o.update(&[b]);
                s.replace_constraint(mv.constraint);
            }
            s.set_mesh_state(points, r.f64s("mesh_flux")?);
        }
        load_field(r, "alpha", &mut s.alpha)?;
        load_field(r, "p_rgh", &mut s.p_rgh)?;
        r.f64s_into("flux", &mut s.flux)?;
        if let Some(c) = s.cavitation.as_mut() {
            // the rates the saved fluxes carry (a checkpoint from before: none)
            if r.has("cavitation.rate") {
                r.f64s_into("cavitation.rate", &mut c.rate)?;
                c.transferred = r.f64("cavitation.transferred")?;
                c.clipped = r.f64("cavitation.clipped")?;
            }
        }
        if let Some(h) = s.heat.as_mut() {
            if !r.has("heat.T") {
                return Err(CheckpointError::Mismatch(
                    "the checkpoint is of a run without heat; this run has the energy equation".into(),
                ));
            }
            load_field(r, "heat.T", &mut h.t)?;
            h.boundary_heat = r.f64("heat.boundary_heat")?;
            h.convected_in = r.f64("heat.convected_in")?;
            h.energy0 = r.f64("heat.energy0")?;
            if let Some(l) = h.lee.as_mut() {
                if r.has("lee.rate") {
                    r.f64s_into("lee.rate", &mut l.rate)?;
                    if r.has("lee.pending") {
                        r.f64s_into("lee.pending", &mut l.pending)?;
                    }
                    l.evaporated = r.f64("lee.evaporated")?;
                    l.condensed = r.f64("lee.condensed")?;
                    l.transferred = r.f64("lee.transferred")?;
                    l.clipped = r.f64("lee.clipped")?;
                    l.vapour_outflow = r.f64("lee.vapour_outflow")?;
                }
            }
        }
        if let Some(mp) = s.multiphase.as_mut() {
            if !r.has("multiphase.0") {
                return Err(CheckpointError::Mismatch(
                    "the checkpoint is of a run with two fluids; this run has more".into(),
                ));
            }
            for (k, f) in mp.fractions.iter_mut().enumerate() {
                load_field(r, &format!("multiphase.{k}"), f)?;
            }
            r.f64s_into("multiphase.clipped", &mut mp.clipped)?;
            r.f64s_into("multiphase.outflow", &mut mp.outflow)?;
            r.f64s_into("multiphase.volume0", &mut mp.volume0)?;
        }
        for (i, u) in s.u.iter_mut().enumerate() {
            load_field(r, &format!("u{i}"), u)?;
        }
        if let Some(t) = s.turbulence.as_mut() {
            for f in t.model.fields_mut() {
                let key = format!("turbulence.{}", f.name);
                if r.has(&key) {
                    load_field(r, &key, f)?;
                }
                f.old = None;
                f.old_old = None;
            }
            if r.has("turbulence.nut") {
                r.f64s_into("turbulence.nut", t.model.nut_mut())?;
            }
            for (name, v) in t.model.state_mut() {
                let key = format!("turbulence.state.{name}");
                if r.has(&key) {
                    r.f64s_into(&key, v)?;
                }
            }
        }
        if let Some(z) = s.zones.as_mut() {
            z.load(r)?;
        }
        if let Some(st) = s.scale.as_mut().and_then(|x| x.statistics.as_mut()) {
            st.load(r)?;
        }
        if r.has("mass.volume0") {
            s.set_mass_monitor(r.f64("mass.volume0")?, r.f64("mass.outflow")?);
            s.overset_volume_correction = r.f64("mass.overset_correction")?;
        }
        // density and boundary values from the loaded fields, then the saved boundary values
        // exactly as the run left them (a boundary set from outside, e.g. a ramped inflow, is
        // not rebuilt by the solver)
        let bounds: Vec<Option<Vec<f64>>> = ["alpha", "p_rgh", "u0", "u1", "u2"]
            .iter()
            .map(|n| r.f64s(&format!("{n}.boundary")).ok())
            .collect();
        s.refresh_after_load();
        if r.has("mass.zone_volume") {
            s.zone_volume = r.f64("mass.zone_volume")?;
        }
        // BDF2's earlier time level (an older checkpoint without it restarts with an Euler step)
        let previous = if r.has("previous.dt") {
            Some(super::inter::PreviousLevel {
                u: [r.f64s("previous.u0")?, r.f64s("previous.u1")?, r.f64s("previous.u2")?],
                flux: r.f64s("previous.flux")?,
                dt: r.f64("previous.dt")?,
            })
        } else {
            None
        };
        s.set_previous_level(previous);
        for (k, b) in bounds.into_iter().enumerate() {
            if let Some(b) = b {
                let f = match k {
                    0 => &mut s.alpha,
                    1 => &mut s.p_rgh,
                    k => &mut s.u[k - 2],
                };
                if b.len() == f.boundary.len() {
                    f.boundary = b;
                }
            }
        }
        // the wall state (u_τ, y+) of an older checkpoint, which has none, comes from the velocity
        let ph = s.settings.phases;
        let (m, u) = (&s.m, &s.u);
        if let Some(t) = s.turbulence.as_mut() {
            t.refresh_wall(m, u, ph.mu_water / ph.rho_water);
            t.load(r)?;
        }
        if let Some(sl) = self.sliding.as_mut() {
            sl.after_load(&mut self.solver, r)?;
        }
        let dt = r.f64("dt")?;
        if r.has("dt.auto") && r.u64("dt.auto")? == 0 {
            self.dt.set(dt);
        } else {
            self.dt.value = dt;
        }
        self.last.dt = if r.has("last_dt") { r.f64("last_dt")? } else { dt };
        self.last.time = self.solver.time;
        self.snapshot = None;
        self.outer = 0;
        Ok(())
    }
}

impl FieldSource for TwoPhase {
    fn zones(&self) -> Vec<ZoneInfo> {
        vec![ZoneInfo {
            name: "Fluid".into(),
            cells: self.m.n_cells(),
        }]
    }

    fn names(&self, _zone: usize) -> Vec<FieldInfo> {
        let f = |name: &str, unit: &str, components| FieldInfo {
            name: name.into(),
            unit: unit.into(),
            components,
        };
        vec![
            f("Water fraction", "", 1),
            f("Velocity", "m/s", 3),
            f("Pressure", "Pa", 1),
            f("Pressure without hydrostatics", "Pa", 1),
            f("Density", "kg/m³", 1),
        ]
        .into_iter()
        .chain(self.cavitation.iter().flat_map(|_| {
            [
                f("Vapour fraction", "", 1),
                f("Mass transfer rate", "kg/(m³·s)", 1),
                f("Absolute pressure", "Pa", 1),
            ]
        }))
        .chain(self.multiphase.iter().flat_map(|mp| {
            mp.fluids
                .iter()
                .map(|fl| f(&format!("Volume fraction of {}", fl.name), "", 1))
                .collect::<Vec<_>>()
        }))
        .chain(self.turbulence.iter().flat_map(|t| {
            let mut v = vec![f("Turbulent viscosity", "m²/s", 1)];
            if t.k().is_some() {
                v.push(f("Turbulent kinetic energy", "m²/s²", 1));
            }
            // the y+ of the wall cells too (the boundary field has it on the faces)
            if !t.wall.faces.is_empty() {
                v.push(f("Wall y+", "", 1));
            }
            if t.curvature.is_some() {
                v.push(f("Curvature correction factor", "", 1));
            }
            v
        }))
        .chain(self.zone_field_names().into_iter().map(|(n, u, k)| f(n, u, k)))
        .chain(self.scale_fields().into_iter().map(|(n, u, k, _)| f(n, u, k)))
        .chain(self.surface_tension.iter().flat_map(|_| {
            [f("Interface curvature", "1/m", 1), f("Surface tension force", "N/m³", 3)]
        }))
        .chain(self.heat.iter().flat_map(|h| {
            let mut v = vec![f("Temperature", "K", 1)];
            if h.lee.is_some() {
                v.push(f("Mass transfer rate", "kg/(m³·s)", 1));
            }
            v
        }))
        .chain(self.rotation.iter().filter(|r| !r.zones.is_empty()).map(|_| f("Relative velocity", "m/s", 3)))
        .collect()
    }

    fn cell_values(&self, _zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        match name {
            // more fluids: everything but the gas (α is their density's share there)
            "Water fraction" => match &self.multiphase {
                Some(mp) => Some(Cow::Owned(mp.liquid())),
                None => Some(Cow::Borrowed(&self.alpha.cells)),
            },
            "Velocity" => Some(Cow::Owned(
                (0..self.m.n_cells())
                    .flat_map(|c| [0, 1, 2].map(|i| self.u[i].cells[c]))
                    .collect(),
            )),
            "Pressure" => Some(Cow::Owned(self.pressure())),
            "Pressure without hydrostatics" => Some(Cow::Borrowed(&self.p_rgh.cells)),
            "Density" => Some(Cow::Borrowed(&self.rho)),
            "Vapour fraction" => self
                .cavitation
                .as_ref()
                .map(|_| Cow::Owned(self.alpha.cells.iter().map(|a| 1.0 - a).collect())),
            "Mass transfer rate" => match (&self.cavitation, self.heat.as_ref().and_then(|h| h.lee.as_ref())) {
                (Some(c), _) => Some(Cow::Borrowed(&c.rate[..])),
                (None, Some(l)) => Some(Cow::Borrowed(&l.rate[..])),
                (None, None) => None,
            },
            "Temperature" => self.heat.as_ref().map(|h| Cow::Borrowed(&h.t.cells[..])),
            "Absolute pressure" => self.cavitation.as_ref().map(|c| {
                Cow::Owned(
                    self.pressure()
                        .into_iter()
                        .map(|p| p + c.reference_pressure)
                        .collect(),
                )
            }),
            "Turbulent viscosity" => self.turbulence.as_ref().map(|t| Cow::Borrowed(t.nut())),
            "Turbulent kinetic energy" => self.turbulence.as_ref().and_then(|t| t.k()).map(Cow::Borrowed),
            "Wall y+" => self.wetted_wall_y_plus_cells().map(Cow::Owned),
            "Curvature correction factor" => self.turbulence.as_ref().and_then(|t| t.curvature.as_ref()).map(|c| Cow::Borrowed(&c.factor[..])),
            _ if name.starts_with("Volume fraction of ") => {
                let mp = self.multiphase.as_ref()?;
                let k = mp.index(name.strip_prefix("Volume fraction of ")?)?;
                Some(Cow::Borrowed(&mp.fractions[k].cells[..]))
            }
            // the velocity seen from the rotors (u − Ω × r in their zones)
            "Relative velocity" => self
                .rotation
                .as_ref()
                .filter(|r| !r.zones.is_empty())
                .map(|r| Cow::Owned(r.relative_velocity(&self.m, &self.u).into_iter().flatten().collect())),
            "Interface curvature" => self.interface_curvature().map(Cow::Owned),
            "Surface tension force" => self.surface_tension_force().map(Cow::Owned),
            // the scale-resolving run's statistics, damping source and the model's own fields
            _ if self.scale.is_some() && self.scale_fields().iter().any(|x| x.0 == name) => {
                self.scale_fields().into_iter().find(|x| x.0 == name).map(|x| Cow::Owned(x.3))
            }
            // the physics zones' fields ("Zone resistance", "Propeller force", "Fan force")
            _ => self.zone_field(name).map(Cow::Owned),
        }
    }

    fn cell_mask(&self, _zone: usize) -> Cow<'_, [CellType]> {
        match &self.constraint {
            Some(c) => Cow::Owned(c.cell_types()),
            None => Cow::Owned(vec![CellType::Active; self.m.n_cells()]),
        }
    }

    fn mesh_view(&self, _zone: usize) -> MeshView<'_> {
        MeshView::Poly {
            mesh: &self.m.mesh,
            transform: Transform::default(),
        }
    }

    /// On every boundary face, for the reports there: the velocity, the pressures, the density,
    /// and the mass (kg/s) and the volume (m³/s) of both fluids that leave through it, as the
    /// solver carries them. Of two fluids also the share of the liquid. With heat: the
    /// temperature (K), and the heat flux into the fluid at walls and inlets (W/m²). With a
    /// turbulence model: the y+ of the first cells on the no-slip walls that the liquid wets.
    fn boundary_names(&self, _zone: usize) -> Vec<FieldInfo> {
        let f = |name: &str, unit: &str, components: usize| FieldInfo { name: name.into(), unit: unit.into(), components };
        let mut v = vec![
            f("Velocity", "m/s", 3),
            f("Pressure", "Pa", 1),
            f("Pressure without hydrostatics", "Pa", 1),
            f("Density", "kg/m³", 1),
            f("Mass flux", "kg/s", 1),
            f("Volume flux", "m³/s", 1),
        ];
        if self.multiphase.is_none() {
            v.push(f("Water fraction", "", 1));
        }
        if self.heat.is_some() {
            v.extend([f("Temperature", "K", 1), f("Wall heat flux", "W/m²", 1), f("Wall temperature", "K", 1)]);
        }
        if self.turbulence.as_ref().is_some_and(|t| !t.wall.faces.is_empty()) {
            v.push(f("Wall y+", "", 1));
        }
        v
    }

    fn boundary_values(&self, _zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        let ni = self.m.n_internal();
        let nb = self.m.mesh.n_faces() - ni;
        // what goes through a face that moves is what the flux has beyond the face's own sweep
        let volume = |b: usize| self.flux[ni + b] - self.mesh_flux[ni + b];
        let density = |b: usize| self.settings.phases.rho(self.alpha.boundary[b]);
        match name {
            "Velocity" => Some(Cow::Owned((0..nb).flat_map(|b| [0, 1, 2].map(|i| self.u[i].boundary[b])).collect())),
            "Pressure" => Some(Cow::Owned(self.boundary_pressure())),
            "Pressure without hydrostatics" => Some(Cow::Borrowed(&self.p_rgh.boundary)),
            "Density" => Some(Cow::Owned((0..nb).map(density).collect())),
            "Mass flux" => Some(Cow::Owned((0..nb).map(|b| density(b) * volume(b)).collect())),
            "Volume flux" => Some(Cow::Owned((0..nb).map(volume).collect())),
            "Water fraction" if self.multiphase.is_none() => Some(Cow::Borrowed(&self.alpha.boundary)),
            "Wall heat flux" => self.heat.as_ref().map(|h| Cow::Borrowed(&h.wall_flux[..])),
            "Temperature" | "Wall temperature" => self.heat.as_ref().map(|h| Cow::Borrowed(&h.t.boundary[..])),
            "Wall y+" => self.wetted_wall_y_plus().map(Cow::Owned),
            _ => None,
        }
    }
}

impl TwoPhase {
    /// The y+ of the wall faces the liquid wets, as the wall law left it, the other boundary
    /// faces NaN (in boundary-face order). The model and its wall law take the liquid's
    /// viscosity on every wall face, so y+ = d u_τ/ν means nothing where the gas is (a dry part
    /// of the hull has air along it, whose ν is about 15 times the water's): those faces are
    /// NaN, and the y+ note and the histograms of the end of a run count the wetted ones only.
    /// None without a turbulence model.
    fn wetted_wall_y_plus(&self) -> Option<Vec<f64>> {
        let t = self.turbulence.as_ref()?;
        let ni = self.m.n_internal();
        let mut v = vec![f64::NAN; self.m.mesh.n_faces() - ni];
        for (w, y) in t.wall.faces.iter().zip(&t.wall.y_plus) {
            if self.alpha.boundary[w.face - ni] >= 0.5 {
                v[w.face - ni] = *y;
            }
        }
        Some(v)
    }

    /// The wall y+ in the cells: the largest of the wetted wall faces a cell owns, as the
    /// pressure-based solver's cell field, and NaN in every other cell, a wall cell whose wall
    /// faces are all dry included.
    fn wetted_wall_y_plus_cells(&self) -> Option<Vec<f64>> {
        let (t, y) = (self.turbulence.as_ref()?, self.wetted_wall_y_plus()?);
        let (ni, own) = (self.m.n_internal(), self.m.mesh.owner());
        let mut cells = vec![f64::NAN; self.m.n_cells()];
        for w in &t.wall.faces {
            // (f64::max takes the number where the other is NaN)
            let c = own[w.face];
            cells[c] = cells[c].max(y[w.face - ni]);
        }
        Some(cells)
    }
}

impl Solver for FreeSurfaceRun {
    fn name(&self) -> String {
        let name = match &self.solver.cavitation {
            Some(c) => {
                // the cavitation number at the reference pressure and speed, when known
                let rho_l = self.solver.settings.phases.rho_water;
                let sigma = match c.reference_speed > 0.0 {
                    true => format!(", σ = {:.3}", c.cavitation_number(0.0, rho_l)),
                    false => String::new(),
                };
                format!(
                    "Finite volume, cavitation (VOF with {} mass transfer{sigma})",
                    c.model.label()
                )
            }
            None => match (&self.solver.multiphase, &self.solver.heat) {
                (Some(mp), _) => format!("Finite volume, {} fluids (VOF)", mp.fluids.len()),
                (None, Some(h)) if h.lee.is_some() => "Finite volume, free surface (VOF) with heat, evaporation and condensation (Lee)".into(),
                (None, Some(_)) => "Finite volume, free surface (VOF) with heat".into(),
                (None, None) => "Finite volume, free surface (VOF)".into(),
            },
        };
        // the turbulence model, when the run has one
        let name = match &self.solver.turbulence {
            Some(t) => format!("{name}, {}", t.model.model().label()),
            None => name,
        };
        // the rotating zones and how each is solved
        match self.solver.rotation.as_ref().filter(|r| !r.zones.is_empty()) {
            Some(r) => {
                let zones: Vec<String> = r.zones.iter().map(|z| format!("{} ({})", z.name, z.treatment.label())).collect();
                format!("{name}, rotating zones: {}", zones.join(", "))
            }
            None => name,
        }
    }

    fn time(&self) -> f64 {
        self.solver.time
    }

    #[cfg(feature = "gpu")]
    fn device_label(&self) -> Option<String> {
        if self.gpu.dev.is_some() {
            Some(format!("GPU, {}, 64-bit numbers{}", self.gpu.adapter, if self.gpu.mixed { " (the pressure solve's multigrid cycle in 32-bit)" } else { "" }))
        } else {
            self.gpu.not_used.as_ref().map(|why| format!("CPU (GPU not used: {why})"))
        }
    }

    #[cfg(feature = "gpu")]
    fn take_device_note(&mut self) -> Option<String> {
        self.gpu.fell_back.take().map(|why| format!("the run goes on the CPU from here: {why}"))
    }

    fn max_dt(&self) -> Option<f64> {
        Some(self.dt.value)
    }

    fn begin_step(&mut self, dt: f64) -> Result<(), SolverError> {
        if !(dt > 0.0 && dt.is_finite()) {
            return Err(SolverError {
                message: format!("time step {dt} s is not positive"),
                node: Some(NodePath::from("solver/time step")),
                hint: Some("Set the time step to automatic, or enter a positive value in seconds.".into()),
                ..Default::default()
            });
        }
        // The run engine passes the step it will use: normally `max_dt()`, i.e. the automatic
        // value; a different value (a user's fixed step) is recorded as such.
        if (dt - self.dt.value).abs() > 1e-12 * dt.abs() {
            self.dt.set(dt);
        }
        self.outer = 0;
        self.snapshot = (self.motion.is_some() || self.overset.is_some()).then(|| self.solver.snapshot());
        if let Some(o) = self.overset.as_mut() {
            o.begin_step();
        }
        // a sliding zone turns by Ω Δt and its interfaces are glued again (`super::sliding`)
        if let Some(sl) = self.sliding.as_mut() {
            sl.advance(&mut self.solver, self.dt.value)?;
        }
        Ok(())
    }

    fn outer_iter(&mut self, bodies: &[RigidBodyState]) -> Result<OuterInfo, SolverError> {
        // One PISO step per outer iteration. With whole-domain motion every outer iteration
        // redoes the step from the start-of-step state with the latest body pose, so the loads
        // the motion model gets back belong to that pose (implicit coupling).
        if let Some(motion) = self.motion.as_mut() {
            use fluidcraft_motion::MeshMotion;
            if self.outer > 0 {
                if let Some(snap) = &self.snapshot {
                    self.solver.restore(snap);
                }
            }
            if let Some(b) = bodies.first() {
                let mut update = motion
                    .apply(bodies)
                    .into_iter()
                    .next()
                    .unwrap_or(fluidcraft_case::MeshUpdate::None);
                if let (Some(w), fluidcraft_case::MeshUpdate::Rigid { zone, transform }) = (&self.morph_weights, &update) {
                    let displacement = self
                        .solver
                        .reference_points()
                        .iter()
                        .zip(w)
                        .map(|(p, w)| {
                            let q = transform.apply(*p);
                            [w * (q[0] - p[0]), w * (q[1] - p[1]), w * (q[2] - p[2])]
                        })
                        .collect();
                    update = fluidcraft_case::MeshUpdate::Deform { zone: *zone, displacement };
                }
                self.solver.apply(&update, self.dt.value);
                // the walls' speed at the end of the step (all of the mesh goes with the body, or each point
                // with its share)
                match (&self.morph_weights, &update) {
                    (_, fluidcraft_case::MeshUpdate::None) => {}
                    (None, _) => self.solver.set_wall_speed(|_, x| Some(b.point_velocity(x))),
                    (Some(w), _) => {
                        let faces: Vec<f64> = {
                            let mesh = &self.solver.m.mesh;
                            (0..mesh.n_faces()).map(|f| mesh.face(f).iter().map(|&p| w[p]).sum::<f64>() / mesh.face(f).len() as f64).collect()
                        };
                        self.solver.set_wall_speed(|f, x| Some(b.point_velocity(x).map(|v| faces[f] * v)));
                    }
                }
                self.body = Some(*b);
            }
        }
        if let Some(overset) = self.overset.as_mut() {
            // Same as above, for an overset body mesh: back to the start of the step, place the
            // body mesh at the latest pose, re-assemble, move the mesh (swept-volume fluxes),
            // fill the cells the hull uncovered, and hand the new interpolation over.
            if self.outer > 0 {
                if let Some(snap) = &self.snapshot {
                    self.solver.restore(snap);
                }
            }
            if let Some(b) = bodies.first() {
                self.solver.constraint = None;
                let mv = overset.update(bodies);
                self.solver.move_mesh(mv.points.clone(), self.dt.value);
                let own = self.solver.m.mesh.owner().to_vec();
                self.solver.set_wall_speed(|f, x| mv.speed(own[f], x));
                self.solver.fill_uncovered(&mv.uncovered, &mv.known);
                self.solver.replace_constraint(mv.constraint);
                self.body = Some(*b);
            }
        }
        self.outer += 1;
        if self.control.max_alpha_substeps > 1 {
            self.solver.settings.alpha_substeps = self.solver.auto_alpha_substeps(
                self.dt.value,
                self.control.max_interface_courant,
                self.control.max_alpha_substeps,
            );
        }
        #[cfg(feature = "gpu")]
        let on_device = self.device_step(self.dt.value);
        #[cfg(not(feature = "gpu"))]
        let on_device: Option<StepReport> = None;
        let r = match on_device {
            Some(r) => r,
            None => self.solver.step(self.dt.value),
        };
        let no_temperature = self.solver.heat.as_ref().and_then(|h| h.t.cells.iter().position(|t| !t.is_finite()));
        // (on the graphics card the largest speed can miss a cell without a number; the sum over the fluxes cannot)
        let diverged = if !(r.max_speed.is_finite() && r.continuity.is_finite()) {
            Some("the velocity became infinite (the run diverged)".to_string())
        } else if r.max_speed >= crate::RUNAWAY {
            Some(format!("the run diverged: the speed reached {:.1e} m/s", r.max_speed))
        } else {
            no_temperature.map(|_| "the temperature diverged".to_string())
        };
        if let Some(message) = diverged {
            let s = &self.solver;
            let bad = (0..s.m.n_cells()).find(|&c| !crate::sane([0, 1, 2].map(|i| s.u[i].cells[c]))).or(no_temperature);
            let mut e = SolverError {
                message,
                node: Some(NodePath::from("solver/time step")),
                cell: bad.map(|c| (0, c)),
                position: bad.map(|c| s.m.mesh.cell_centres()[c]),
                hint: Some(format!(
                    "The free-surface Courant number was {:.2} (limit {}). Lower the largest Courant number and the largest time step of the physics' time stepping ({}, value.set, field time_stepping), and check the mesh near this point.",
                    r.interface_courant, self.control.max_interface_courant, if self.physics_node.is_empty() { "physics" } else { &self.physics_node }
                )),
                ..Default::default()
            };
            if !self.physics_node.is_empty() {
                use fluidcraft_case::solver::two_digits;
                // half the largest Courant number and half the time step the run was taking
                let (co, dt) = (two_digits(self.control.max_courant / 2.0), two_digits(self.dt.value / 2.0));
                e = e.with_fix(
                    format!("Lower the largest Courant number to {co} and the largest time step to {dt} s, and run again"),
                    "value.set",
                    serde_json::json!({"node": self.physics_node, "field": "time_stepping", "value": {"target_max_courant": co, "max_dt": dt}}),
                );
            }
            return Err(e);
        }
        self.last = r;
        Ok(OuterInfo {
            residuals: vec![
                Residual {
                    field: "pressure".into(),
                    value: r.pressure_residual,
                },
                Residual {
                    field: "continuity".into(),
                    value: r.continuity,
                },
            ],
            converged: true,
        })
    }

    fn end_step(&mut self) -> Result<StepInfo, SolverError> {
        let r = self.last;
        if self.sliding.is_some() || self.solver.rotation.is_some() {
            self.check_rotation();
        }
        // time statistics (a scale-resolving run or one that asks for them)
        self.solver.add_statistics(r.time, r.dt);
        self.refresh_dt();
        let mut residuals = vec![
            Residual {
                field: "pressure".into(),
                value: r.pressure_residual,
            },
            Residual {
                field: "water volume error".into(),
                value: r.mass_error.abs(),
            },
        ];
        if let Some(mp) = &self.solver.multiphase {
            // every fluid's volume error, relative to the domain's volume
            for (fl, e) in mp.fluids.iter().zip(mp.volume_errors(&self.solver.m)) {
                residuals.push(Residual {
                    field: format!("{} volume error", fl.name.to_lowercase()),
                    value: e.abs(),
                });
            }
        }
        if self.solver.cavitation.is_some() {
            // the cavity volume monitor, m³
            residuals.push(Residual {
                field: "vapour volume".into(),
                value: super::cavitation::Cavitation::vapour_volume(
                    &self.solver.m,
                    &self.solver.alpha.cells,
                ),
            });
        }
        if let Some(h) = &self.solver.heat {
            // the energy balance, relative to the energy turned over
            residuals.push(Residual {
                field: "energy balance error".into(),
                value: h.energy_error(&self.solver.m, &self.solver.alpha.cells).1.abs(),
            });
        }
        Ok(StepInfo {
            time: r.time,
            cfl_flow: Some(r.courant),
            cfl_iface: Some(r.interface_courant),
            residuals,
            outer_iters: 1,
        })
    }

    fn courant_spot(&self, dt: f64) -> Option<fluidcraft_case::solver::CourantSpot> {
        self.solver.courant_spot(dt)
    }

    fn fields(&self) -> &dyn FieldSource {
        &self.solver
    }

    fn sample(&self, reports: &[ReportSpec]) -> Vec<Sample> {
        let s = &self.solver;
        let vol = s.m.mesh.cell_volumes();
        let t = s.time;
        reports
            .iter()
            .filter_map(|r| {
                let (value, unit) = match &r.quantity {
                    ReportQuantity::Force { body, direction } => {
                        let patches = body.iter().cloned().collect::<Vec<_>>();
                        let f = self.wall_force(&patches);
                        (f[0] * direction[0] + f[1] * direction[1] + f[2] * direction[2], "N")
                    }
                    ReportQuantity::VolumeIntegral {
                        field,
                        zone: None,
                        component,
                    } => {
                        let v = s.cell_values(0, field)?;
                        let n = if field == "Velocity" { 3 } else { 1 };
                        (
                            v.chunks(n).zip(vol).map(|(x, w)| x[*component.min(&(n - 1))] * w).sum(),
                            if field == "Water fraction"
                                || field == "Vapour fraction"
                                || field.starts_with("Volume fraction of ")
                            {
                                "m³"
                            } else {
                                ""
                            },
                        )
                    }
                    ReportQuantity::VolumeAverage {
                        field,
                        zone: None,
                        component,
                    } => {
                        let v = s.cell_values(0, field)?;
                        let n = if field == "Velocity" { 3 } else { 1 };
                        let total: f64 = vol.iter().sum();
                        (
                            v.chunks(n)
                                .zip(vol)
                                .map(|(x, w)| x[*component.min(&(n - 1))] * w)
                                .sum::<f64>()
                                / total,
                            "",
                        )
                    }
                    ReportQuantity::FieldAt {
                        field,
                        point,
                        component,
                    } => {
                        let cc = s.m.mesh.cell_centres();
                        let d2 = |c: usize| (0..3).map(|i| (cc[c][i] - point[i]).powi(2)).sum::<f64>();
                        let c = (0..s.m.n_cells()).min_by(|&a, &b| d2(a).total_cmp(&d2(b)))?;
                        let v = s.cell_values(0, field)?;
                        let n = if field == "Velocity" { 3 } else { 1 };
                        (v[c * n + (*component).min(n - 1)], "")
                    }
                    ReportQuantity::SurfaceHeight { point } => {
                        let mut cache = self.probes.lock().ok()?;
                        let key = point.map(f64::to_bits);
                        if !cache.iter().any(|(k, _)| *k == key) {
                            let up = crate::vof::inter::up_axis(s.settings.gravity);
                            cache.push((key, super::waves::WaveProbe::new(&s.m, *point, up).ok()?));
                        }
                        let probe = &cache.iter().find(|(k, _)| *k == key)?.1;
                        (probe.surface(s), "m")
                    }
                    _ => return None,
                };
                Some(Sample {
                    id: r.id.clone(),
                    t,
                    value,
                    unit: unit.into(),
                })
            })
            .collect()
    }

    fn body_loads(&self) -> Vec<BodyLoads> {
        // A moving body with no surfaces in the mesh feels no fluid (rather than the force on
        // every wall, which is what a fixed-body force report sums when no patch is named).
        if self.motion.is_some() && self.body_patches.is_empty() {
            return vec![BodyLoads::default()];
        }
        vec![self.wall_load(self.body.map(|b| b.pos).unwrap_or([0.0; 3]))]
    }

    fn wall_faces(&self, patches: &[String]) -> Vec<fluidcraft_case::solver::WallFace> {
        self.solver.wall_faces(patches)
    }

    /// Every wall patch, as the force on the whole part takes them ([`FreeSurfaceRun::wall_force`]
    /// with no patches named), with the moment about the origin.
    fn surface_loads(&self) -> Vec<fluidcraft_case::solver::SurfaceLoad> {
        self.solver
            .m
            .mesh
            .patches()
            .iter()
            .filter(|p| p.kind == fluidcraft_mesh::PatchKind::Wall)
            .map(|p| {
                let (mut force, mut moment, mut pf, mut pm) = ([0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]);
                for (x, fp, fv) in self.solver.wall_tractions(&p.name) {
                    let df = [fp[0] + fv[0], fp[1] + fv[1], fp[2] + fv[2]];
                    for i in 0..3 {
                        force[i] += df[i];
                        pf[i] += fp[i];
                    }
                    moment[0] += x[1] * df[2] - x[2] * df[1];
                    moment[1] += x[2] * df[0] - x[0] * df[2];
                    moment[2] += x[0] * df[1] - x[1] * df[0];
                    pm[0] += x[1] * fp[2] - x[2] * fp[1];
                    pm[1] += x[2] * fp[0] - x[0] * fp[2];
                    pm[2] += x[0] * fp[1] - x[1] * fp[0];
                }
                fluidcraft_case::solver::SurfaceLoad { surface: p.name.clone(), force, moment, pressure_force: pf, pressure_moment: pm, split: true }
            })
            .collect()
    }

    /// What the physics zones found when they were built and since (a disk across the free
    /// surface, a fan beyond its curve).
    fn warnings(&self) -> Vec<String> {
        let mut v = self.solver.zone_warnings();
        // the rotating zones': at the start (a frozen rotor across the surface) and since
        if let Some(r) = &self.solver.rotation {
            v.extend(r.warnings.iter().cloned());
        }
        v.extend(self.told.iter().map(|(_, words)| words.clone()));
        v
    }

    /// The physics zones' figures (pressure drops, drag and lift of nets, thrust and torque of
    /// disks), the surface tension's and the rotating zones' (each zone's treatment and liquid
    /// share, each rotor's torque and power in each fluid, a sliding zone's turn and interfaces),
    /// and where the curvature correction damps or raises the turbulence, for the output window.
    fn report_lines(&self) -> Vec<String> {
        let mut v = self.solver.zone_report_lines();
        v.extend(self.solver.surface_tension_report());
        if let Some(h) = &self.solver.heat {
            v.extend(h.report(&self.solver.m, &self.solver.alpha.cells));
        }
        if let Some(r) = &self.solver.rotation {
            v.extend(r.report_lines(&self.solver));
        }
        if let Some(sl) = &self.sliding {
            v.extend(sl.report_lines(&self.solver, self.last.dt));
        }
        v.extend(self.solver.turbulence.as_ref().and_then(|t| t.curvature.as_ref()).map(|c| c.summary()));
        v
    }
}
