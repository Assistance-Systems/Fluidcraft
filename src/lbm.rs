// SPDX-License-Identifier: AGPL-3.0-or-later
//! The lattice Boltzmann wind tunnel behind the shared [`fluidcraft_case::Solver`] contract, so
//! the run engine, reports, post-processing and checkpoints treat it like any other solver.
//!
//! LBM is explicit with a time step fixed by the lattice ([`Solver::max_dt`]): a requested
//! step of Δt advances round(Δt / δt) lattice steps in one outer iteration, which is always
//! converged. Fields for drawing are copied from the device by [`LbmSolver::sync_fields`]
//! (it downloads from the GPU, so the run engine calls it only when a picture is wanted).

use crate::sim::Sums;
use crate::solver::Pops;
use crate::tunnel::{Sample, TunnelCase};
use fluidcraft_case::checkpoint::{CheckpointError, Checkpointable, Reader, Writer};
use fluidcraft_case::field::{CellType, FieldInfo, FieldSource, MeshView, ZoneInfo};
use fluidcraft_case::motion::{RigidBodyState, Transform};
use fluidcraft_case::solver::{BodyLoads, OuterInfo, ReportQuantity, ReportSpec, Sample as CaseSample, Solver, SolverError, StepInfo};
use std::borrow::Cow;

/// Cell data in physical units, copied from the solver.
#[derive(Default)]
struct Snapshot {
    velocity: Vec<f64>,
    pressure: Vec<f64>,
    /// What the fluid carries: the fields of [`crate::carried::Carries::shown`].
    carried: Vec<Vec<f64>>,
    mask: Vec<CellType>,
}

pub struct LbmSolver {
    pub case: TunnelCase,
    steps: usize,
    last: Option<Sample>,
    snap: Snapshot,
}

impl LbmSolver {
    pub fn new(case: TunnelCase) -> LbmSolver {
        LbmSolver { case, steps: 1, last: None, snap: Snapshot::default() }
    }

    /// The latest averaged force sample.
    pub fn last_sample(&self) -> Option<Sample> {
        self.last.clone()
    }

    /// Copy velocity and pressure (physical units) for [`FieldSource`].
    pub fn sync_fields(&mut self) {
        let c = &mut self.case;
        let uscale = c.dx / c.dt; // lattice → m/s
        let rho = c.report_context().rho;
        let s = c.sim.state();
        let (dens, vel) = s.fields();
        self.snap.velocity = vel.iter().flat_map(|v| v.map(|x| x as f64 * uscale)).collect();
        // p − p∞ = c_s² (ρ_lat − 1) ρ (dx/dt)², c_s² = 1/3
        self.snap.pressure = dens.iter().map(|&d| (d as f64 - 1.0) / 3.0 * rho * uscale * uscale).collect();
        self.snap.mask = s.flags.iter().map(|&f| if crate::solver::is_solid(f) { CellType::Solid } else { CellType::Active }).collect();
        let (s, cells) = (c.sim.setup(), c.cells());
        self.snap.carried = c.carries().fields(cells, |k, cell| s.amount(k, cell));
    }
}

/// Advance `k` lattice steps, not limited by the case's own run length (the run engine's
/// stopping criteria decide when to stop), and average the force over them.
fn advance(c: &mut TunnelCase, k: usize) -> Sample {
    let rho = c.report_context().rho;
    let scale = rho * c.dx * c.dx * (c.dx / c.dt).powi(2);
    let (mut f, mut t, mut n) = ([0f64; 3], [0f64; 3], 0);
    while n < k {
        let ch = c.run_chunk(k - n);
        for a in 0..3 {
            f[a] += ch.force[a];
            t[a] += ch.torque[a];
        }
        n += ch.steps;
    }
    let n = n.max(1) as f64;
    let f = f.map(|v| v / n * scale);
    // lever arms are in finest cells
    let lever = c.sim.levels_cached().finest_dx();
    let m = crate::tunnel::about_origin(c.moment_ref(), f, t.map(|v| v / n * scale * lever));
    Sample { step: c.step, time: c.step as f64 * c.dt, force: f, moment: m, cd: c.cd(f[0]), probes: Default::default(), loads: Default::default(), courant: [f64::NAN; 2], surface_stats: vec![] }
}

fn write_state(case: &TunnelCase, w: &mut Writer) {
    let st = case.sim.setup();
    w.u64("step", case.step as u64);
    w.u64("lattice_time", st.time as u64);
    w.u64("cells", case.cells() as u64);
    let b = st.populations().to_le_bytes();
    w.bytes("populations", &b);
    // how fast the fluid goes along walls that take the friction of the law of the wall
    let along = st.wall_speeds();
    if !along.is_empty() {
        w.f64s("wall_speeds", &along);
    }
    // how hard its fans and propellers push, which follows the flow with a delay
    if !case.zones().is_empty() {
        w.f64s("zone_loads", &case.zones().state(case.step));
    }
    // the mean of the strain, which no eddy has
    let steady = st.steady_strain();
    if !steady.is_empty() {
        w.f64s("steady_strain", &steady);
    }
    // heat, gases and smoke
    if st.carries() {
        w.f64s("carried", &st.all_amounts());
    }
    // the mean of the flow so far
    let (looks, since) = st.looks();
    if looks > 0 {
        w.u64("mean_looks", looks);
        w.u64("mean_since", since as u64);
        w.bytes("means", &st.means_so_far().iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<_>>());
    }
    // the sample under way as far as it has come
    let s = case.sim.sums();
    if s.steps > 0 {
        w.u64("sample_steps", s.steps as u64);
        w.f64s("sample_force", &s.force);
        w.f64s("sample_torque", &s.torque);
        w.f64s("sample_surfaces", s.surf.as_flattened());
        w.str("sample_surface_names", &case.surface_names().join("\n"));
    }
}

/// The sample that was under way when a state was saved. None where it was saved at the end of one, where it is from
/// before samples were kept, and where the part's surfaces have other names now: a new sample starts then.
fn read_sums(case: &TunnelCase, r: &Reader) -> Result<Option<Sums>, CheckpointError> {
    if !r.has("sample_steps") || r.str("sample_surface_names")? != case.surface_names().join("\n") {
        return Ok(None);
    }
    let mut s = Sums { steps: r.u64("sample_steps")? as usize, ..Default::default() };
    r.f64s_into("sample_force", &mut s.force)?;
    r.f64s_into("sample_torque", &mut s.torque)?;
    s.surf = r.f64s("sample_surfaces")?.as_chunks::<6>().0.to_vec();
    Ok(Some(s))
}

/// A tunnel's state in the checkpoint format, as [`LbmSolver`] saves it (for the solution
/// history of runs that drive a [`TunnelCase`] directly). Syncs a GPU run first.
pub fn state_bytes(case: &mut TunnelCase) -> Vec<u8> {
    case.sim.state();
    let mut w = Writer::new();
    write_state(case, &mut w);
    w.finish()
}

/// Put a state saved by [`state_bytes`] (or [`LbmSolver`]'s checkpoint) into `case`: the
/// populations, the lattice time, the step and the sample under way. The lattice must be the same size; refined grids
/// cannot be restarted yet.
pub fn read_state(case: &mut TunnelCase, r: &Reader) -> Result<(), CheckpointError> {
    if r.u64("cells")? as usize != case.cells() {
        return Err(CheckpointError::Mismatch(format!(
            "the checkpoint is for a lattice of {} cells, this one has {} (the part, the grid or the tunnel changed)",
            r.u64("cells")?,
            case.cells()
        )));
    }
    let step = r.u64("step")? as usize;
    let t = r.u64("lattice_time")? as usize;
    let b = r.bytes("populations")?;
    let n = case.sim.setup().populations().len();
    let f = Pops::from_le_bytes(&b, n).ok_or_else(|| CheckpointError::Mismatch("the saved state does not fit this lattice".into()))?;
    let along = if r.has("wall_speeds") { Some(r.f64s("wall_speeds")?) } else { None };
    // (a state from before the fluid carried anything has none of it: it begins now)
    let carried = if r.has("carried") { Some(r.f64s("carried")?) } else { None };
    let steady = if r.has("steady_strain") { Some(r.f64s("steady_strain")?) } else { None };
    let means = if r.has("means") {
        let sums = r.bytes("means")?.as_chunks::<4>().0.iter().map(|b| f32::from_le_bytes(*b)).collect::<Vec<_>>();
        Some(((r.u64("mean_looks")?, r.u64("mean_since")? as usize), sums))
    } else {
        None
    };
    let (from, dt) = (case.asked_means_from().unwrap_or(0.0), case.dt);
    let mut err = None;
    let put = |s: &mut crate::solver::Solver| {
        err = s.set_populations(&f, t).err();
        s.set_wall_speeds(along.as_deref());
        if let Some(v) = carried.filter(|_| s.carries()) {
            err = err.take().or(s.set_amounts(&v).err());
        }
        // (nor has it the mean of the strain, which then follows from now on)
        if let Some(v) = steady.filter(|_| !s.steady.strain.is_empty()) {
            err = err.take().or(s.set_steady_strain(&v).err());
        }
        // (means that began before the time that the case asks for now begin again)
        if let Some((looks, v)) = means.filter(|m| m.0 .1 as f64 * dt >= from) {
            s.go_on_with_means(looks, v);
        }
    };
    case.sim.replace_state(put).map_err(CheckpointError::Mismatch)?;
    if let Some(e) = err {
        return Err(CheckpointError::Mismatch(e));
    }
    case.set_step(step);
    // (a state from before the case had its zones has no loads of theirs)
    let loads = if r.has("zone_loads") { Some(r.f64s("zone_loads")?) } else { None };
    case.go_on_with_zones(loads.as_deref());
    if let Some(s) = read_sums(case, r)? {
        case.sim.go_on_with(s);
    }
    Ok(())
}

/// Write the tunnel's state into `w` (syncs a GPU run first), as [`state_bytes`] does.
pub fn write_state_into(case: &mut TunnelCase, w: &mut Writer) {
    case.sim.state();
    write_state(case, w);
}

/// Whether the tunnel's state can be saved for a restart now (one grid level; refined grids
/// cannot be restarted yet).
pub fn restartable(case: &TunnelCase) -> bool {
    case.sim.level_count() == 1
}

/// One grid level of a tunnel with its flow in physical units, as [`tunnel_fields`] takes it for
/// post-processing snapshots.
pub struct LevelFields {
    /// "Tunnel" for the whole tunnel (level 0), "Tunnel, level 1", ... for the refinement boxes.
    pub name: String,
    pub dims: [usize; 3],
    /// Lower corner of the first cell (the lattice nodes are the cell centres), m.
    pub origin: [f64; 3],
    pub spacing: f64,
    /// m/s, x, y, z per cell.
    pub velocity: Vec<f64>,
    /// Pa, relative to the free stream.
    pub pressure: Vec<f64>,
    /// What the fluid carries: the fields of [`crate::carried::Carries::shown`] of the tunnel ([`TunnelCase::carries`]).
    pub carried: Vec<Vec<f64>>,
    /// The flow over time. `None`: the run keeps no means, or has not looked at the flow yet.
    pub means: Option<MeanFields>,
    /// Solid cells, and [`CellType::Hole`] where another level holds the flow: coarse cells under
    /// a finer box and the fine cells along a box's edge (they overlap coarse cells that are
    /// solved), so every point of the tunnel is drawn from exactly one level.
    pub mask: Vec<CellType>,
}

/// The flow of a grid level over time, in physical units ([`TunnelCase::means_from`]).
pub struct MeanFields {
    /// m/s, x, y, z per cell.
    pub velocity: Vec<f64>,
    /// Pa, relative to the free stream.
    pub pressure: Vec<f64>,
    /// How far the velocity swings about its mean along x, y and z (root mean square), m/s.
    pub velocity_rms: Vec<f64>,
    /// How the swings along two axes go together: the mean of u'v', u'w' and v'w', m²/s².
    pub shear: Vec<f64>,
    /// The energy of the swings, ½ (u'u' + v'v' + w'w'), m²/s².
    pub energy: Vec<f64>,
    /// How far the pressure swings about its mean (root mean square), Pa.
    pub pressure_rms: Vec<f64>,
    /// What the run carries ([`crate::carried::Carries::over_time`]): a value per cell of each field.
    pub carried: Vec<Vec<f64>>,
}

impl MeanFields {
    /// Those of the grid of `s`, whose velocities are in 1/`uscale` m/s, in a fluid of the density `rho`, kg/m³, that `carries` something.
    fn of(s: &crate::solver::Solver, uscale: f64, rho: f64, carries: &crate::carried::Carries) -> Option<MeanFields> {
        s.mean(0)?;
        let all: Vec<crate::solver::Mean> = (0..s.grid.n()).map(|cell| s.mean(cell).unwrap_or_default()).collect();
        let (square, pressure) = (uscale * uscale, rho * uscale * uscale / 3.0);
        Some(MeanFields {
            velocity: all.iter().flat_map(|m| m.velocity.map(|u| u * uscale)).collect(),
            pressure: all.iter().map(|m| (m.density - 1.0) * pressure).collect(),
            velocity_rms: all.iter().flat_map(|m| [0, 1, 2].map(|k| m.swings[k].max(0.0).sqrt() * uscale)).collect(),
            shear: all.iter().flat_map(|m| [3, 4, 5].map(|k| m.swings[k] * square)).collect(),
            energy: all.iter().map(|m| 0.5 * (m.swings[0] + m.swings[1] + m.swings[2]) * square).collect(),
            pressure_rms: all.iter().map(|m| m.density_swings.max(0.0).sqrt() * pressure).collect(),
            carried: carries.fields_of(carries.over_time().into_iter().map(|f| f.0), all.len(), |k, cell| s.mean_amount(k, cell).map_or(f64::NAN, |a| a[0])),
        })
    }
}

/// Every grid level of `case` with its velocity and pressure in physical units (brings the
/// whole field back from the GPU).
pub fn tunnel_fields(case: &mut TunnelCase) -> Vec<LevelFields> {
    // lattice → m/s; the same on every level, as each halves both the spacing and the time step
    let uscale = case.dx / case.dt;
    let rho = case.report_context().rho;
    let carries = case.carries().clone();
    let r = case.sim.levels();
    let covered: Vec<Vec<bool>> = (0..r.levels.len())
        .map(|l| {
            let mut c = vec![false; r.levels[l].solver.grid.n()];
            for cv in r.levels.get(l + 1).map_or(&[][..], |next| &next.covered[..]) {
                c[cv.cell] = true;
            }
            c
        })
        .collect();
    r.levels
        .iter()
        .enumerate()
        .map(|(l, lv)| {
            let (s, g) = (&lv.solver, lv.solver.grid);
            let (dens, vel) = s.fields();
            let parent = lv.region.map(|reg| (reg, r.levels[l - 1].solver.grid));
            let mask = (0..g.n())
                .map(|i| {
                    // a fine cell is drawn where its parent cell is overwritten from it
                    let outside = parent.is_some_and(|(reg, pg)| {
                        let c = g.coords3(i);
                        !covered[l - 1][pg.idx(reg.lo[0] + c[0] / 2, reg.lo[1] + c[1] / 2, reg.lo[2] + c[2] / 2)]
                    });
                    if covered[l][i] || outside {
                        CellType::Hole
                    } else if crate::solver::is_solid(s.flags[i]) {
                        CellType::Solid
                    } else {
                        CellType::Active
                    }
                })
                .collect();
            LevelFields {
                name: if l == 0 { "Tunnel".into() } else { format!("Tunnel, level {l}") },
                dims: g.dims(),
                origin: g.origin.map(|o| o - 0.5 * g.dx),
                spacing: g.dx,
                velocity: vel.iter().flat_map(|v| v.map(|x| x as f64 * uscale)).collect(),
                // p − p∞ = c_s² (ρ_lat − 1) ρ (dx/dt)², c_s² = 1/3
                pressure: dens.iter().map(|&d| (d as f64 - 1.0) / 3.0 * rho * uscale * uscale).collect(),
                carried: carries.fields(g.n(), |k, cell| s.amount(k, cell)),
                means: MeanFields::of(s, uscale, rho, &carries),
                mask,
            }
        })
        .collect()
}

impl Checkpointable for LbmSolver {
    fn save(&self, w: &mut Writer) {
        // a GPU run must be synced by the caller (state()) before saving; the setup copy is
        // current after sync_fields or any state() call
        write_state(&self.case, w);
    }

    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        read_state(&mut self.case, r)
    }
}

impl FieldSource for LbmSolver {
    fn zones(&self) -> Vec<ZoneInfo> {
        vec![ZoneInfo { name: "Tunnel".into(), cells: self.case.cells() }]
    }
    fn names(&self, _: usize) -> Vec<FieldInfo> {
        let flow = [FieldInfo { name: "Velocity".into(), unit: "m/s".into(), components: 3 }, FieldInfo { name: "Pressure".into(), unit: "Pa".into(), components: 1 }];
        let carried = self.case.carries().shown().into_iter().map(|(_, name, unit)| FieldInfo { name, unit: unit.into(), components: 1 });
        flow.into_iter().chain(carried).collect()
    }
    fn cell_values(&self, _: usize, name: &str) -> Option<Cow<'_, [f64]>> {
        let v = match name {
            "Velocity" => &self.snap.velocity,
            "Pressure" => &self.snap.pressure,
            _ => self.snap.carried.get(self.case.carries().shown().iter().position(|s| s.1 == name)?)?,
        };
        (!v.is_empty()).then(|| Cow::Borrowed(&v[..]))
    }
    fn cell_mask(&self, _: usize) -> Cow<'_, [CellType]> {
        Cow::Borrowed(&self.snap.mask)
    }
    fn mesh_view(&self, _: usize) -> MeshView<'_> {
        let g = &self.case.sim.setup().grid;
        // lattice nodes sit at origin + i·dx; the view's cells are centred on them
        let origin = g.origin.map(|o| o - 0.5 * g.dx);
        MeshView::Lattice { dims: g.dims(), origin, spacing: g.dx, transform: Transform::default() }
    }
}

impl Solver for LbmSolver {
    fn name(&self) -> String {
        format!("Lattice Boltzmann ({})", crate::tunnel::collision_name(self.case.sim.setup().collision))
    }
    fn time(&self) -> f64 {
        self.case.step as f64 * self.case.dt
    }
    fn max_dt(&self) -> Option<f64> {
        Some(self.case.dt)
    }
    fn begin_step(&mut self, dt: f64) -> Result<(), SolverError> {
        if dt.is_nan() || dt <= 0.0 {
            return Err(SolverError::new("the time step must be above zero"));
        }
        self.steps = ((dt / self.case.dt).round() as usize).max(1);
        Ok(())
    }
    fn outer_iter(&mut self, _bodies: &[RigidBodyState]) -> Result<OuterInfo, SolverError> {
        // explicit: the whole step happens in the first outer iteration
        if self.steps > 0 {
            let s = advance(&mut self.case, self.steps);
            if !s.force.iter().all(|f| f.is_finite()) {
                return Err(SolverError {
                    node: Some("solvers/solver".into()),
                    hint: Some("the lattice is too coarse for this speed and viscosity; use a finer Fidelity level, lower the speed, or switch to the finite-volume solver".into()),
                    ..SolverError::new("the flow diverged (forces are not finite)")
                });
            }
            self.last = Some(s);
            self.steps = 0;
        }
        Ok(OuterInfo { residuals: vec![], converged: true })
    }
    fn end_step(&mut self) -> Result<StepInfo, SolverError> {
        Ok(StepInfo { time: self.time(), cfl_flow: Some(self.case.u_lat * 3f64.sqrt()), cfl_iface: None, residuals: vec![], outer_iters: 1 })
    }
    fn fields(&self) -> &dyn FieldSource {
        self
    }
    fn sample(&self, reports: &[ReportSpec]) -> Vec<CaseSample> {
        let Some(s) = self.last.as_ref() else { return vec![] };
        reports
            .iter()
            .filter_map(|r| match &r.quantity {
                ReportQuantity::Force { direction, .. } => {
                    let n = (direction[0].powi(2) + direction[1].powi(2) + direction[2].powi(2)).sqrt().max(1e-300);
                    let v = (0..3).map(|a| s.force[a] * direction[a] / n).sum();
                    Some(CaseSample { id: r.id.clone(), t: s.time, value: v, unit: "N".into() })
                }
                ReportQuantity::Moment { axis, origin, .. } => {
                    // the sample's moment is about the origin: M_p = M_0 − p × F
                    let (f, m) = (s.force, s.moment);
                    let d = [-origin[0], -origin[1], -origin[2]];
                    let mp = [m[0] + d[1] * f[2] - d[2] * f[1], m[1] + d[2] * f[0] - d[0] * f[2], m[2] + d[0] * f[1] - d[1] * f[0]];
                    let n = (axis[0].powi(2) + axis[1].powi(2) + axis[2].powi(2)).sqrt().max(1e-300);
                    let v = (0..3).map(|a| mp[a] * axis[a] / n).sum();
                    Some(CaseSample { id: r.id.clone(), t: s.time, value: v, unit: "N m".into() })
                }
                _ => None,
            })
            .collect()
    }
    fn body_loads(&self) -> Vec<BodyLoads> {
        vec![BodyLoads { force: self.last.as_ref().map(|s| s.force).unwrap_or_default(), moment: [0.0; 3] }]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tunnel::{InitOpts, TunnelOpts};

    fn ball_case() -> TunnelCase {
        ball_in(1e-3)
    }

    /// A ball in a fluid with the kinematic viscosity `nu`.
    fn ball_in(nu: f64) -> TunnelCase {
        let tris = crate::stl::icosphere([0.0; 3], 0.05, 1);
        let o = TunnelOpts { cells: 8, speed: 1.0, nu, rho: 1.0, init: InitOpts::default(), ..TunnelOpts::default() };
        TunnelCase::new(crate::geometry::TriMesh::new(tris), &o, false).unwrap()
    }

    #[test]
    fn lbm_through_the_contract_matches_the_direct_path() {
        let mut direct = ball_case();
        let mut s = LbmSolver::new(ball_case());
        let dt = s.max_dt().unwrap();
        let mut f = [0.0; 3];
        for _ in 0..4 {
            f = direct.advance(5).force;
            let info = fluidcraft_case::solver::step_coupled(&mut s, &mut [], 5.0 * dt, 3, 0.0).unwrap();
            assert_eq!(info.outer_iters, 1);
        }
        let g = s.last_sample().unwrap().force;
        assert!((0..3).all(|a| (g[a] - f[a]).abs() <= 1e-12 * f[0].abs()), "same physics either way: {g:?} {f:?}");
        assert!((s.time() - 20.0 * dt).abs() < 1e-12);
        let r = s.sample(&[ReportSpec { id: "Drag".into(), quantity: ReportQuantity::Force { body: None, direction: [2.0, 0.0, 0.0] } }]);
        assert_eq!(r[0].value, g[0]);

        s.sync_fields();
        let fs = s.fields();
        assert_eq!(fs.cell_values(0, "Velocity").unwrap().len(), 3 * s.case.cells());
        assert!(fs.cell_mask(0).contains(&CellType::Solid), "the ball is masked");
        let (lo, hi) = fluidcraft_case::field::field_range(fs, 0, "Velocity").unwrap();
        assert!(lo >= 0.0 && hi > 0.5 && hi < 3.0, "speeds near the inlet speed: {lo} {hi}");
    }

    #[test]
    fn tunnel_fields_draw_every_point_from_one_level() {
        let tris = crate::stl::icosphere([0.0; 3], 0.5, 2);
        let refinement = crate::tunnel::RefineOpts { mode: crate::tunnel::RefineMode::Fixed, levels: 1, wake: 1.0, ..Default::default() };
        let o = TunnelOpts { cells: 8, flow_throughs: 0.05, refinement, ..TunnelOpts::default() };
        let mut c = TunnelCase::new(crate::geometry::TriMesh::new(tris), &o, false).unwrap();
        c.advance(3);
        let f = tunnel_fields(&mut c);
        assert_eq!(f.iter().map(|l| l.name.as_str()).collect::<Vec<_>>(), ["Tunnel", "Tunnel, level 1"]);
        assert_eq!((f[0].dims, f[1].spacing), (c.dims, f[0].spacing / 2.0));
        for l in &f {
            assert_eq!((l.velocity.len(), l.pressure.len(), l.mask.len()), (3 * l.dims.iter().product::<usize>(), l.mask.len(), l.dims.iter().product()));
            assert!(l.velocity.iter().chain(&l.pressure).all(|v| v.is_finite()));
        }
        // the cells that are not cut out fill the tunnel exactly once
        let kept: f64 = f.iter().map(|l| l.mask.iter().filter(|m| **m != CellType::Hole).count() as f64 * l.spacing.powi(3)).sum();
        let tunnel = f[0].dims.iter().product::<usize>() as f64 * f[0].spacing.powi(3);
        assert!((kept / tunnel - 1.0).abs() < 1e-12, "{kept} of {tunnel}");
        assert!(f[0].mask.contains(&CellType::Hole) && f[1].mask.contains(&CellType::Hole));
        assert!(f[1].mask.contains(&CellType::Solid), "the ball is on the finest level");
        // the box's cells start at the lower face of the first coarse cell it refines
        let reg = c.sim.levels_cached().levels[1].region.unwrap();
        assert!((0..3).all(|a| (f[1].origin[a] - (f[0].origin[a] + reg.lo[a] as f64 * f[0].spacing)).abs() < 1e-12));
        let speeds: Vec<f64> =
            (0..f[0].mask.len()).filter(|i| f[0].mask[*i] == CellType::Active).map(|i| f[0].velocity[3 * i..3 * i + 3].iter().map(|v| v * v).sum::<f64>().sqrt()).collect();
        let mean = speeds.iter().sum::<f64>() / speeds.len() as f64;
        assert!(mean > 0.5 * o.speed && mean < 1.5 * o.speed, "about the free-stream speed around the box: {mean}");
    }

    #[test]
    fn checkpoint_restart_is_exact() {
        let mut a = LbmSolver::new(ball_case());
        let dt = a.max_dt().unwrap();
        fluidcraft_case::solver::step_coupled(&mut a, &mut [], 7.0 * dt, 1, 0.0).unwrap();
        let _ = a.case.sim.state();
        let mut w = Writer::new();
        w.object("lbm", &a);
        let bytes = w.finish();
        fluidcraft_case::solver::step_coupled(&mut a, &mut [], 5.0 * dt, 1, 0.0).unwrap();

        let mut b = LbmSolver::new(ball_case());
        Reader::new(bytes).unwrap().object("lbm", &mut b).unwrap();
        assert_eq!(b.case.step, 7);
        fluidcraft_case::solver::step_coupled(&mut b, &mut [], 5.0 * dt, 1, 0.0).unwrap();
        assert_eq!(b.last_sample().unwrap().force, a.last_sample().unwrap().force, "restart continues exactly");
        // another lattice size is refused
        let o = TunnelOpts { cells: 10, speed: 1.0, nu: 1e-3, rho: 1.0, ..TunnelOpts::default() };
        let mut c = LbmSolver::new(TunnelCase::new(crate::geometry::TriMesh::new(crate::stl::icosphere([0.0; 3], 0.05, 1)), &o, false).unwrap());
        let mut w = Writer::new();
        w.object("lbm", &b);
        assert!(Reader::new(w.finish()).unwrap().object("lbm", &mut c).is_err());
    }

    /// At a Reynolds number of a million the walls take the friction of the law of the wall. How fast the fluid goes along them
    /// is saved too: a run goes on as if it had not stopped, and one saved without it goes on from what the fluid does.
    #[test]
    fn a_restart_goes_on_with_the_law_of_the_wall() {
        let mut a = ball_in(1e-7);
        assert!(a.wall_law && !ball_in(1e-3).wall_law);
        a.advance(20);
        let saved = Reader::new(state_bytes(&mut a)).unwrap();
        assert!(saved.has("wall_speeds"));
        let mut b = ball_in(1e-7);
        read_state(&mut b, &saved).unwrap();
        let [there, here] = [&mut a, &mut b].map(|c| c.advance(10).force);
        assert_eq!(there, here, "a restart continues exactly");
        // without them
        let mut c = ball_in(1e-7);
        read_state(&mut c, &saved).unwrap();
        c.sim.replace_state(|s| s.set_wall_speeds(None)).unwrap();
        let other = c.advance(10).force;
        assert!(other != here && (other[0] / here[0] - 1.0).abs() < 0.1, "{other:?} and {here:?}");
    }
}
