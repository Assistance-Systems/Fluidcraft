// SPDX-License-Identifier: AGPL-3.0-or-later
//! The coupled solver: the finite-volume flow solver with a structure on some of its walls,
//! behind the shared solver contract ([`Solver`]), so a run from a case file, Studio or the MCP
//! server drives it like any flow solver.
//!
//! **Transient flow**, every time step:
//! 1. predict where the structure will be at the end of the step (linear extrapolation of the
//!    last two steps) and morph the mesh there;
//! 2. each coupling iteration (one [`Solver::outer_iter`]): up to `flow_iterations` PIMPLE
//!    iterations of the flow; the pressure and friction on the coupled walls go to the
//!    structure, which answers with its displacement; the coupler (explicit, or implicit with
//!    constant relaxation, Aitken or IQN-ILS) gives the next displacement and the mesh is
//!    morphed there, from where it was at the start of the step, so the swept volumes, and with
//!    them the space conservation law, hold for the whole step;
//! 3. the coupled walls move with the mesh: their velocity is the face centres' motion over the
//!    step, by the same backward difference (BDF2) as the flow's time derivative.
//!
//! **Steady flow**: once the flow has settled, the structure is solved statically (K d = F)
//! every `flow_iterations` SIMPLEC iterations, relaxed like coupling iterations.
//!
//! Every move is checked for folded cells. The coupling residual joins the flow's residuals
//! ("FSI coupling"), the mesh displacement is a field for scenes, and every step's coupling
//! record (iterations, residual, the monitor point's displacement, the force on the coupled
//! walls, the smallest cell volume left) can be written to a CSV file (`fsi.csv` in the run
//! folder).

use crate::coupling::{Coupler, CouplerSettings, CouplingScheme};
use crate::morph::{auto_radius, check_volumes, MorphSettings, Morpher};
use crate::structure::{StructuralSolver, V3};
use crate::transfer::Transfer;
use fluidcraft_case::checkpoint::{CheckpointError, Checkpointable, Reader, Writer};
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::fsi::FsiCoupling;
use fluidcraft_case::issue::NodePath;
use fluidcraft_case::motion::RigidBodyState;
use fluidcraft_case::solver::{BodyLoads, OuterInfo, ReportSpec, Residual, Sample, Solver, SolverError, StepInfo, SurfaceLoad, WallFace};
use fluidcraft_fv::solver::FvSolver;
use std::borrow::Cow;
use std::io::Write;
use std::path::Path;

/// Name of the coupling residual among the flow's residuals.
pub const RESIDUAL: &str = "FSI coupling";
/// Name of the mesh displacement field (scenes).
pub const DISPLACEMENT_FIELD: &str = "Mesh displacement";
/// Columns of the coupling record (`fsi.csv`).
pub const RECORD_HEADER: &str = "step,time,iterations,residual,converged,dx,dy,dz,fx,fy,fz,min_volume_ratio,relaxation";
/// Steady flow: the first exchange waits this many times `flow_iterations` SIMPLEC iterations,
/// so the structure does not take the loads of the starting field.
pub const STEADY_SETTLE: usize = 5;

const HINT_STRUCTURE: &str =
    "check the structure's settings (supports, stiffness, mass); an external structural solver must be running and speak the FSI protocol, version 1 (docs/models/fsi.md)";

/// How the coupling went over a run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CouplingStats {
    /// Time steps (transient) or exchanges (steady) recorded.
    pub steps: usize,
    /// Coupling iterations over all steps.
    pub iterations: usize,
    pub max_iterations: usize,
    /// Steps that ended at the iteration limit without converging.
    pub unconverged: usize,
    /// Largest displacement of the monitor point, m.
    pub max_displacement: f64,
    /// Smallest cell volume over its volume as built.
    pub min_volume_ratio: f64,
}

impl Default for CouplingStats {
    fn default() -> Self {
        CouplingStats { steps: 0, iterations: 0, max_iterations: 0, unconverged: 0, max_displacement: 0.0, min_volume_ratio: 1.0 }
    }
}

impl CouplingStats {
    fn add(&mut self, iterations: usize, converged: bool, displacement: f64, volume_ratio: f64) {
        self.steps += 1;
        self.iterations += iterations;
        self.max_iterations = self.max_iterations.max(iterations);
        self.unconverged += usize::from(!converged);
        self.max_displacement = self.max_displacement.max(displacement);
        self.min_volume_ratio = self.min_volume_ratio.min(volume_ratio);
    }

    /// In plain words, for the run log.
    pub fn describe(&self) -> String {
        let mut s = format!(
            "FSI: {} coupling steps, {:.1} coupling iterations per step on average (at most {}); largest displacement of the monitor point {:.3e} m; smallest cell volume {:.0} % of its volume as built",
            self.steps,
            self.iterations as f64 / self.steps.max(1) as f64,
            self.max_iterations,
            self.max_displacement,
            100.0 * self.min_volume_ratio
        );
        if self.unconverged > 0 {
            s.push_str(&format!("; {} steps stopped at the iteration limit before the coupling converged: allow more coupling iterations, or use IQN-ILS", self.unconverged));
        }
        if self.min_volume_ratio < 0.2 {
            s.push_str("; the morphed mesh is close to folding: refine near the structure, widen the morphing radius, or use an overset mesh for motions this large");
        }
        s
    }
}

/// A run's coupling record (`fsi.csv`) summed up; None when there is none.
pub fn read_record(csv: &Path) -> Option<CouplingStats> {
    let text = std::fs::read_to_string(csv).ok()?;
    let mut st = CouplingStats::default();
    for line in text.lines().skip(1) {
        let v: Vec<f64> = line.split(',').map(|x| x.trim().parse().unwrap_or(f64::NAN)).collect();
        if v.len() < 13 {
            continue;
        }
        let d = (v[5] * v[5] + v[6] * v[6] + v[7] * v[7]).sqrt();
        st.add(v[2] as usize, v[4] != 0.0, if d.is_finite() { d } else { 0.0 }, if v[11].is_finite() { v[11] } else { 1.0 });
    }
    (st.steps > 0).then_some(st)
}

/// The finite-volume flow solver coupled to a structure.
pub struct FsiSolver {
    pub fv: FvSolver,
    pub structure: Box<dyn StructuralSolver>,
    pub coupler: Coupler,
    /// The case's coupling object.
    pub coupling: FsiCoupling,
    transient: bool,
    rho: f64,
    node: NodePath,
    /// The coupled mesh patches, in mesh order, and their faces in that order.
    patches: Vec<String>,
    faces: Vec<usize>,
    face_transfer: Transfer,
    /// How the morpher's moving points follow the structure.
    point_transfer: Transfer,
    pub morpher: Morpher,
    centres0: Vec<V3>,
    vol0: Vec<f64>,
    /// Mesh points and coupled face centres at the start of this step; face centres at the
    /// start of the previous one.
    start_points: Vec<V3>,
    fc_start: Vec<V3>,
    fc_prev: Option<Vec<V3>>,
    /// The mesh has moved this step.
    moved: bool,
    /// The structure's displacement the mesh is at.
    input: Vec<f64>,
    pub monitor_point: V3,
    monitor: Transfer,
    /// Total force on the coupled walls at the latest exchange, N.
    pub force: V3,
    /// The smallest cell volume over its volume as built, now.
    pub volume_ratio: f64,
    pub stats: CouplingStats,
    steady_iterations: usize,
    exchanges: usize,
    record: Option<std::io::BufWriter<std::fs::File>>,
}

fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn norm(a: V3) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn flat(v: &[V3]) -> Vec<f64> {
    v.iter().flat_map(|x| x.iter().copied()).collect()
}

fn unflat(v: &[f64]) -> Vec<V3> {
    v.as_chunks::<3>().0.to_vec()
}

impl FsiSolver {
    /// Couple `structure` to the walls of `fv` that `coupling` names. `rho` is the fluid's
    /// density (the flow solver works with kinematic pressure).
    pub fn new(fv: FvSolver, coupling: &FsiCoupling, structure: Box<dyn StructuralSolver>, transient: bool, rho: f64) -> Result<FsiSolver, SolverError> {
        let node = NodePath::new(&["fsi", &coupling.name]);
        let fail = |m: String, hint: &str| SolverError { node: Some(node.clone()), hint: Some(hint.into()), ..SolverError::new(format!("FSI \"{}\": {m}", coupling.name)) };
        let mesh = &fv.flow.m.mesh;
        let patches: Vec<String> = mesh.patches().iter().filter(|p| coupling.surfaces.contains(&p.name)).map(|p| p.name.clone()).collect();
        let missing: Vec<&str> = coupling.surfaces.iter().filter(|s| !patches.contains(s)).map(String::as_str).collect();
        if !missing.is_empty() {
            return Err(fail(
                format!("the mesh has no surface {}", missing.join(", ")),
                "mesh the case again so its parts' surfaces are in the mesh, or pick surfaces the mesh has",
            ));
        }
        let faces: Vec<usize> = mesh.patches().iter().filter(|p| patches.contains(&p.name)).flat_map(|p| p.faces()).collect();
        let pts = mesh.points();
        let fc = mesh.face_centres();
        let face_centres: Vec<V3> = faces.iter().map(|&f| fc[f]).collect();
        let surface_points: Vec<V3> = faces.iter().flat_map(|&f| mesh.face(f).iter().map(|&i| pts[i])).collect();
        let settings = MorphSettings {
            radius: coupling.morphing.radius.unwrap_or_else(|| auto_radius(&surface_points)),
            max_points: coupling.morphing.max_points,
            tolerance: coupling.morphing.tolerance,
        };
        let morpher = Morpher::new(mesh, &patches, settings).map_err(|e| fail(e, "check the coupled surfaces and the morphing settings"))?;
        let moving: Vec<V3> = morpher.moving.iter().map(|&i| pts[i]).collect();
        let point_transfer = structure.transfer(&moving, coupling.mapping).map_err(|e| fail(e, HINT_STRUCTURE))?;
        let face_transfer = structure.transfer(&face_centres, coupling.mapping).map_err(|e| fail(e, HINT_STRUCTURE))?;
        let centroid = {
            let n = moving.len().max(1) as f64;
            let s = moving.iter().fold([0.0; 3], |a, &p| add(a, p));
            [s[0] / n, s[1] / n, s[2] / n]
        };
        let monitor_point = coupling.monitor_point.or_else(|| structure.monitor_point()).unwrap_or(centroid);
        let monitor = structure.transfer(&[monitor_point], coupling.mapping).map_err(|e| fail(e, HINT_STRUCTURE))?;
        let q0 = structure.displacement();
        let mut coupler = Coupler::new(CouplerSettings::from_case(coupling), structure.dof_scale());
        coupler.set_start(&q0);
        let centres0 = mesh.cell_centres().to_vec();
        let vol0 = mesh.cell_volumes().to_vec();
        let start_points = pts.to_vec();
        Ok(FsiSolver {
            structure,
            coupler,
            coupling: coupling.clone(),
            transient,
            rho,
            node,
            patches,
            faces,
            face_transfer,
            point_transfer,
            morpher,
            centres0,
            vol0,
            start_points,
            fc_start: face_centres,
            fc_prev: None,
            moved: false,
            input: q0,
            monitor_point,
            monitor,
            force: [0.0; 3],
            volume_ratio: 1.0,
            stats: CouplingStats::default(),
            steady_iterations: 0,
            exchanges: 0,
            record: None,
            fv,
        })
    }

    /// Write the coupling record of every step to `path` (CSV, [`RECORD_HEADER`]).
    pub fn record_to(&mut self, path: &Path) -> std::io::Result<()> {
        let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
        writeln!(w, "{RECORD_HEADER}")?;
        w.flush()?;
        self.record = Some(w);
        Ok(())
    }

    /// Outer iterations the run engine should allow per time step: one per coupling iteration.
    pub fn max_outer(&self) -> usize {
        self.coupling.outer_iterations()
    }

    /// Displacement of the monitor point now (the structure's accepted state), m.
    pub fn monitor_displacement(&self) -> V3 {
        self.monitor.displacements(&self.structure.displacement())[0]
    }

    /// The coupled patches.
    pub fn patches(&self) -> &[String] {
        &self.patches
    }

    fn error(&self, message: String, hint: &str) -> SolverError {
        SolverError { node: Some(self.node.clone()), hint: Some(hint.into()), ..SolverError::new(format!("FSI \"{}\": {message}", self.coupling.name)) }
    }

    fn residual(&self) -> Residual {
        let r = self.coupler.residual;
        Residual { field: RESIDUAL.into(), value: if r.is_finite() { r } else { 1.0 } }
    }

    /// The fluid's forces on the coupled faces, as generalised forces on the structure.
    fn loads(&mut self) -> Vec<f64> {
        let names: Vec<&str> = self.patches.iter().map(String::as_str).collect();
        let rho = self.rho;
        let f: Vec<V3> = self.fv.flow.patch_face_forces(&names).into_iter().flat_map(|(_, faces)| faces).map(|(_, df)| df.map(|v| v * rho)).collect();
        debug_assert_eq!(f.len(), self.faces.len());
        self.force = f.iter().fold([0.0; 3], |a, &b| add(a, b));
        self.face_transfer.forces(&f)
    }

    /// Mesh points with the structure at `q`.
    fn morph(&mut self, q: &[f64]) -> Result<Vec<V3>, SolverError> {
        let d = self.point_transfer.displacements(q);
        let all = self.morpher.displacements(&d).map_err(|e| self.error(e, "check the morphing settings"))?;
        Ok(self.morpher.reference.iter().zip(&all).map(|(&p, &d)| add(p, d)).collect())
    }

    /// Move the mesh and the coupled walls to the structure at `q`.
    fn place(&mut self, q: &[f64]) -> Result<(), SolverError> {
        let points = self.morph(q)?;
        if self.transient {
            if self.moved {
                // back to the start of the step first, so the swept volumes (the mesh flux)
                // are booked from there, and the old fluxes follow the faces
                self.fv.flow.move_mesh(self.start_points.clone());
            }
            self.fv.flow.move_mesh(points);
            self.moved = true;
            self.set_wall_velocity();
        } else {
            self.fv.flow.m.set_points(points);
        }
        self.input = q.to_vec();
        self.check_mesh(q)
    }

    /// The no-slip condition on the moving walls: the velocity of each face centre over the
    /// step, by the time scheme's backward difference.
    fn set_wall_velocity(&mut self) {
        let Some(t) = self.fv.flow.transient.as_ref() else {
            return;
        };
        let dt = t.dt;
        let ni = self.fv.flow.m.n_internal();
        let bdf2 = self.fv.flow.u[0].old_old.is_some();
        let fc = self.fv.flow.m.mesh.face_centres();
        let vel: Vec<V3> = self
            .faces
            .iter()
            .enumerate()
            .map(|(k, &f)| {
                let (x1, x0) = (fc[f], self.fc_start[k]);
                match (&self.fc_prev, bdf2) {
                    (Some(p), true) => [0, 1, 2].map(|i| (1.5 * x1[i] - 2.0 * x0[i] + 0.5 * p[k][i]) / dt),
                    _ => [0, 1, 2].map(|i| (x1[i] - x0[i]) / dt),
                }
            })
            .collect();
        for (k, &f) in self.faces.iter().enumerate() {
            for (i, u) in self.fv.flow.u.iter_mut().enumerate() {
                u.boundary[f - ni] = vel[k][i];
            }
        }
    }

    /// The cell-volume guard: a clear error when morphing folded a cell.
    fn check_mesh(&mut self, q: &[f64]) -> Result<(), SolverError> {
        match check_volumes(&self.fv.flow.m.mesh, &self.vol0) {
            Ok((_, ratio)) => {
                self.volume_ratio = ratio;
                Ok(())
            }
            Err((c, ratio)) => {
                let moved = self.point_transfer.displacements(q).iter().map(|&d| norm(d)).fold(0.0, f64::max);
                let explicit = self.coupling.coupling == CouplingScheme::Explicit;
                let mut hint = String::from(
                    "the structure moves further than morphing this mesh can follow: widen the morphing radius, make the cells near the structure finer, or, for motions this large, use an overset mesh or remesh",
                );
                if explicit {
                    hint.push_str("; if the motion grew step by step, the explicit coupling may be unstable (a light structure in a dense fluid): couple implicitly");
                }
                Err(SolverError {
                    cell: Some((0, c)),
                    position: Some(self.centres0[c]),
                    ..self.error(
                        format!(
                            "morphing folded a cell of the mesh: its volume went to {ratio:.2} times its volume as built, with the structure's surface moved up to {moved:.3e} m"
                        ),
                        &hint,
                    )
                })
            }
        }
    }

    /// Steady flow: one static solve of the structure with the latest loads.
    fn exchange_static(&mut self) -> Result<(), SolverError> {
        // a round of coupling iterations, from where the structure is, until it converges or
        // reaches the iteration limit; then the next round
        if self.exchanges == 0 || self.coupler.done() {
            let q = self.input.clone();
            self.coupler.begin_step(&q);
        }
        self.exchanges += 1;
        let f = self.loads();
        self.structure.begin_step(None).map_err(|e| self.error(e, HINT_STRUCTURE))?;
        let qt = self.structure.solve(&f).map_err(|e| self.error(e, HINT_STRUCTURE))?;
        self.structure.end_step().map_err(|e| self.error(e, HINT_STRUCTURE))?;
        let next = self.coupler.update(&qt);
        self.place(&next)?;
        let d = norm(self.monitor_displacement());
        self.stats.add(1, self.coupler.converged, d, self.volume_ratio);
        self.write_record(self.exchanges, self.steady_iterations as f64, 1);
        Ok(())
    }

    fn write_record(&mut self, step: usize, time: f64, iterations: usize) {
        let d = self.monitor_displacement();
        let Some(w) = self.record.as_mut() else {
            return;
        };
        let c = &self.coupler;
        let r = if c.residual.is_finite() { c.residual } else { 1.0 };
        let _ = writeln!(
            w,
            "{step},{time:.9e},{iterations},{r:.6e},{},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.9e},{:.6e},{:.6e}",
            u8::from(c.converged),
            d[0],
            d[1],
            d[2],
            self.force[0],
            self.force[1],
            self.force[2],
            self.volume_ratio,
            c.relaxation()
        );
        let _ = w.flush();
    }
}

impl Drop for FsiSolver {
    fn drop(&mut self) {
        self.structure.finish("the run is over");
    }
}

impl Solver for FsiSolver {
    fn name(&self) -> String {
        let scheme = match (self.coupling.coupling, self.coupling.acceleration) {
            (CouplingScheme::Explicit, _) => "explicit".to_string(),
            (_, a) => format!(
                "implicit, {}",
                match a {
                    fluidcraft_case::fsi::Acceleration::Constant => "constant relaxation",
                    fluidcraft_case::fsi::Acceleration::Aitken => "Aitken",
                    fluidcraft_case::fsi::Acceleration::IqnIls => "IQN-ILS",
                }
            ),
        };
        format!("{}, with FSI: {} ({scheme})", self.fv.name(), self.structure.name())
    }
    fn time(&self) -> f64 {
        self.fv.time()
    }
    fn max_dt(&self) -> Option<f64> {
        self.fv.max_dt()
    }
    fn set_numerics(&mut self, numerics: &fluidcraft_case::numerics::FvNumerics) {
        self.fv.set_numerics(numerics);
    }
    fn begin_step(&mut self, dt: f64) -> Result<(), SolverError> {
        self.fv.begin_step(dt)?;
        if !self.transient {
            return Ok(());
        }
        let fc = self.fv.flow.m.mesh.face_centres();
        let now: Vec<V3> = self.faces.iter().map(|&f| fc[f]).collect();
        self.fc_prev = Some(std::mem::replace(&mut self.fc_start, now));
        self.start_points = self.fv.flow.m.mesh.points().to_vec();
        self.moved = false;
        self.structure.begin_step(Some(dt)).map_err(|e| self.error(e, HINT_STRUCTURE))?;
        let q0 = self.coupler.predict(true);
        self.coupler.begin_step(&q0);
        self.place(&q0)
    }
    fn outer_iter(&mut self, bodies: &[RigidBodyState]) -> Result<OuterInfo, SolverError> {
        let every = self.coupling.flow_iterations.max(1);
        if !self.transient {
            let mut info = self.fv.outer_iter(bodies)?;
            self.steady_iterations += 1;
            let first = STEADY_SETTLE * every;
            if self.steady_iterations >= first && (self.steady_iterations - first).is_multiple_of(every) {
                self.exchange_static()?;
            }
            info.residuals.push(self.residual());
            return Ok(info);
        }
        let mut flow = None;
        for _ in 0..every {
            let i = self.fv.outer_iter(bodies)?;
            let settled = i.converged;
            flow = Some(i);
            if settled {
                break;
            }
        }
        let mut info = flow.expect("at least one flow iteration");
        let f = self.loads();
        let qt = self.structure.solve(&f).map_err(|e| self.error(e, HINT_STRUCTURE))?;
        let next = self.coupler.update(&qt);
        let done = self.coupler.done();
        if !done {
            self.place(&next)?;
        }
        info.residuals.push(self.residual());
        info.converged = done;
        Ok(info)
    }
    fn end_step(&mut self) -> Result<StepInfo, SolverError> {
        if self.transient {
            self.structure.end_step().map_err(|e| self.error(e, HINT_STRUCTURE))?;
            let q = self.structure.displacement();
            self.coupler.end_step(&q);
        }
        let mut s = self.fv.end_step()?;
        s.residuals.push(self.residual());
        if self.transient {
            let d = norm(self.monitor_displacement());
            let (it, conv) = (self.coupler.iteration, self.coupler.converged);
            self.stats.add(it, conv, d, self.volume_ratio);
            let step = self.stats.steps;
            self.write_record(step, s.time, it);
        }
        Ok(s)
    }
    fn fields(&self) -> &dyn FieldSource {
        self
    }
    fn sample(&self, reports: &[ReportSpec]) -> Vec<Sample> {
        self.fv.sample(reports)
    }
    fn body_loads(&self) -> Vec<BodyLoads> {
        self.fv.body_loads()
    }
    fn wall_faces(&self, patches: &[String]) -> Vec<WallFace> {
        self.fv.wall_faces(patches)
    }
    fn surface_loads(&self) -> Vec<SurfaceLoad> {
        self.fv.surface_loads()
    }
}

impl FieldSource for FsiSolver {
    fn zones(&self) -> Vec<ZoneInfo> {
        self.fv.zones()
    }
    fn names(&self, zone: usize) -> Vec<FieldInfo> {
        let mut v = self.fv.names(zone);
        v.push(FieldInfo { name: DISPLACEMENT_FIELD.into(), unit: "m".into(), components: 3 });
        v
    }
    fn cell_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        if name == DISPLACEMENT_FIELD {
            let cc = self.fv.flow.m.mesh.cell_centres();
            return Some(Cow::Owned(cc.iter().zip(&self.centres0).flat_map(|(a, b)| [a[0] - b[0], a[1] - b[1], a[2] - b[2]]).collect()));
        }
        self.fv.cell_values(zone, name)
    }
    fn cell_mask(&self, zone: usize) -> Cow<'_, [CellType]> {
        self.fv.cell_mask(zone)
    }
    fn mesh_view(&self, zone: usize) -> MeshView<'_> {
        self.fv.mesh_view(zone)
    }
    fn boundary_names(&self, zone: usize) -> Vec<FieldInfo> {
        self.fv.boundary_names(zone)
    }
    fn boundary_values(&self, zone: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        self.fv.boundary_values(zone, name)
    }
}

impl Checkpointable for FsiSolver {
    fn save(&self, w: &mut Writer) {
        self.fv.save(w);
        w.scope("fsi", |w| {
            w.f64s("points", &flat(self.fv.flow.m.mesh.points()));
            w.f64s("fc_start", &flat(&self.fc_start));
            w.f64s("input", &self.input);
            w.u64("steady_iterations", self.steady_iterations as u64);
            w.u64("exchanges", self.exchanges as u64);
            w.scope("structure", |w| self.structure.save(w));
            w.scope("coupler", |w| self.coupler.save(w, !self.transient));
            // the fluxes the mesh had in the last step, which the next one's second-order time derivative needs
            self.fv.flow.save_motion(w);
        });
    }

    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        // a restart file of the flow alone starts the structure at rest
        if !r.has("fsi/points") {
            return self.fv.load(r);
        }
        let points = unflat(&r.scope("fsi", |r| r.f64s("points"))?);
        if points.len() != self.morpher.reference.len() {
            return Err(CheckpointError::Mismatch("the restart file is for another mesh".into()));
        }
        self.fv.flow.m.set_points(points.clone());
        self.fv.load(r)?;
        r.scope("fsi", |r| -> Result<(), CheckpointError> {
            self.fc_start = unflat(&r.f64s("fc_start")?);
            self.input = r.f64s("input")?;
            self.steady_iterations = r.u64("steady_iterations")? as usize;
            self.exchanges = r.u64("exchanges")? as usize;
            r.scope("structure", |r| self.structure.load(r))?;
            r.scope("coupler", |r| self.coupler.load(r))?;
            self.fv.flow.load_motion(r)
        })?;
        if self.fc_start.len() != self.faces.len() {
            return Err(CheckpointError::Mismatch("the restart file couples other surfaces".into()));
        }
        self.start_points = points;
        self.fc_prev = None;
        self.moved = false;
        if let Ok((_, ratio)) = check_volumes(&self.fv.flow.m.mesh, &self.vol0) {
            self.volume_ratio = ratio;
        }
        Ok(())
    }
}
