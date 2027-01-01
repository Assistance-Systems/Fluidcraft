// SPDX-License-Identifier: AGPL-3.0-or-later
//! Builds the HTML report of a case and its run ([`fluidcraft_report::Report`]). Studio and the
//! `report.html` command both call [`build`], so the report is the same whoever asks for it.
//!
//! Every setting the run used is listed with its source: "user" when it differs from
//! FluidCraft's default, "default" when untouched, and "auto" with the rule and its inputs when
//! FluidCraft computed it (grid, cell size, time step, Reynolds number, LES switch).

use crate::changes::shown;
use crate::report_table::{End, Row, Trend};
use crate::surface_reports::{Lacking, Recorder, Slot};
use fluidcraft::case::{Case, Logic, RefArea, ReportContext, ReportKind, RunKind, SolverMethod, XAxis};
use fluidcraft::preflight::{level_of, Level};
use fluidcraft::reports::Window;
use fluidcraft::tunnel::{bytes_per_cell, collision_name, grids_of, lattice_speed, layout, level_cells, memory_of, InitMode, Sample, TunnelOpts, U_LAT};
use fluidcraft_case::boundary_values::BoundaryValues;
use fluidcraft_case::results::PanelRecord;
use fluidcraft_case::solver::EnergySpot;
use fluidcraft_case::units::{point, written, In};
use fluidcraft_motion::panels::{Panel, PanelHistory};
use fluidcraft_report::sections::PanelSection;
use fluidcraft_report::goals::{ConvergenceRule, GoalStats};
use fluidcraft_report::html::num;
use fluidcraft_report::text::t;
use fluidcraft_report::uncertainty::{Convergence, Estimate};
use fluidcraft_report::{
    source, Accepted, Fidelity, Figure, Finding, Goal, Lang, Light, Report, RunDetails, RunGroup, RunInfo, RunRow, Setting, Severity, Source, Stamp, Standing,
};
use std::path::Path;

/// Lattice speed of the inlet in lattice units (the solver's Mach-number choice).
/// Cells across the part below which a run is a preview whatever its convergence.
pub const PREVIEW_CELLS: usize = 48;
/// Panels the report's table lists at most (worst first; `panels.csv` has them all).
const PANEL_ROWS: usize = 30;

/// What the run produced, as far as the report needs it.
pub struct RunData<'a> {
    /// "finished", "stopped", "failed", "running".
    pub state: String,
    pub reason: Option<String>,
    pub samples: &'a [Sample],
    pub ctx: Option<ReportContext>,
    pub wall_s: f64,
    pub device: String,
    /// The run folder, when the run was read from disk.
    pub stored: Option<String>,
    /// The hull panel pressures the run recorded, when it did.
    pub panels: Option<&'a PanelRecord>,
    /// The residuals the run measured, for the residual plot.
    pub residuals: &'a [crate::run::ResidualRow],
    /// What the run said of itself when it started: its solver, its cells, and what its set-up
    /// made it warn about.
    pub summary: &'a str,
    /// Where the flow it ended with is wrong, when the solver found that it is.
    pub energy_spot: Option<&'a EnergySpot>,
    /// The files of its parts hold other shapes now than those it had.
    pub other_parts: bool,
    /// Another version of FluidCraft made it, whose rules for automatic values can have been others.
    pub other_version: bool,
}

/// A run read back from its folder (`<output>/runs/<NNN>/`, see [`fluidcraft_case::results`]):
/// the one source for reports and studies, whether the run is still in memory or not.
pub struct StoredRun {
    pub dir: std::path::PathBuf,
    pub manifest: fluidcraft_case::results::RunManifest,
    /// The case exactly as it ran.
    pub case: Case,
    pub samples: Vec<Sample>,
    pub ctx: Option<ReportContext>,
    /// The hull panel pressures (`panels.json`, `panels.csv`): None until
    /// [`StoredRun::with_records`] reads them, and when the run recorded none.
    pub panels: Option<PanelRecord>,
    /// The residuals the run measured (`residuals.csv`), read in the normalisation of the
    /// stored case's residual plot; none for a run from before 0.10, which kept none.
    pub residuals: Vec<crate::run::ResidualRow>,
    /// What its values of the reports on derived parts and of field functions are of.
    recorder: Recorder,
    /// The file with what the flow it ended with had on its boundaries, when it kept that.
    boundaries: Option<std::path::PathBuf>,
    /// How often its values have become others since it was read ([`StoredRun::follow`],
    /// [`StoredRun::give`]).
    pub given: usize,
}

impl StoredRun {
    /// Read a run folder. The force samples are the `Fx`, `Fy`, `Fz` and `Cd` columns; the
    /// reference values are the run's own (`run.json`), or for a run from before 0.10 the
    /// reference area is recovered from Fx/Cd = ½ ρ U² A, so coefficients come out exactly as
    /// the solver computed them.
    pub fn load(dir: &Path) -> Result<StoredRun, String> {
        use fluidcraft_case::results::{read_manifest, read_samples};
        let manifest = read_manifest(dir).map_err(|e| format!("{}: {e}", dir.join("run.json").display()))?;
        let toml = std::fs::read_to_string(dir.join("case.fluidcraft.toml")).map_err(|e| format!("{}: {e}", dir.join("case.fluidcraft.toml").display()))?;
        let case = Case::from_toml(&toml).map_err(|e| format!("the stored case of {} cannot be read: {e}", dir.display()))?;
        let (head, rows) = read_samples(dir).map_err(|e| format!("{}: {e}", dir.join("samples.csv").display()))?;
        let col = |name: &str| head.iter().position(|h| fluidcraft_case::results::column_name(h) == name);
        let (fx, fy, fz, cd) = (col("Fx"), col("Fy"), col("Fz"), col("Cd"));
        // runs from before 0.9.3 have no moments: those reports come out as NaN, not as 0
        let (mx, my, mz) = (col("Mx"), col("My"), col("Mz"));
        let get = |r: &[f64], i: Option<usize>| i.and_then(|i| r.get(i).copied()).unwrap_or(f64::NAN);
        let samples: Vec<Sample> = rows
            .iter()
            .map(|r| Sample {
                step: get(r, Some(0)) as usize,
                time: get(r, Some(1)),
                force: [get(r, fx), get(r, fy), get(r, fz)],
                moment: [get(r, mx), get(r, my), get(r, mz)],
                cd: get(r, cd),
                probes: Default::default(),
                loads: Default::default(),
                courant: [f64::NAN; 2],
                surface_stats: vec![],
            })
            .collect();
        // point probes: one column each, named as in crate::session::probe_columns. They and
        // the loads come after the fixed columns, so the last column of a name is theirs even
        // when a report is called "Fx" or "Cd"
        let own = |name: &str| head.iter().rposition(|h| fluidcraft_case::results::column_name(h) == name);
        let specs = fluidcraft::case::probe_specs(&case.reports);
        let cols = crate::session::probe_columns(&case.reports);
        let probe_cols: Vec<Option<usize>> = cols.iter().map(|c| own(&c.name)).collect();
        let mut samples = samples;
        // reports on named surfaces: one column each, named as in crate::session::load_columns
        let loads = fluidcraft::case::surface_load_specs(&case.reports);
        let load_cols: Vec<Option<usize>> = crate::session::load_columns(&case.reports).iter().map(|c| own(&c.name)).collect();
        for (s, r) in samples.iter_mut().zip(&rows) {
            let values: Vec<f64> = probe_cols.iter().map(|i| get(r, *i)).collect();
            s.probes = Sample::probe_slots(&specs, &values);
            let values: Vec<f64> = load_cols.iter().map(|i| get(r, *i)).collect();
            s.loads = Sample::load_slots(&loads, &values);
        }
        // the flow Courant number of a finite-volume run in time: the last two columns
        let (cmax, cmean) = (own(crate::session::COURANT_MAX), own(crate::session::COURANT_MEAN));
        for (s, r) in samples.iter_mut().zip(&rows) {
            s.courant = [get(r, cmax), get(r, cmean)];
        }
        // surface statistics and pressure drops: reports.csv, a column per report
        let taken = crate::surface_reports::read_into(dir, &case, &mut samples)?;
        // the reference values the run kept; runs from before 0.10 kept none, and their
        // reference area is recovered from Fx/Cd = ½ ρ U² A
        let ctx = match &manifest.reference {
            Some(r) => Some(
                ReportContext::new(r.density, r.speed, r.area, r.length)
                    .of_section(case.section().is_some())
                    .starting_at(case.start_temperature())
                    .with_statics(r.reports.iter().map(|(n, v)| (n.as_str(), *v))),
            ),
            None => {
                let o = case.tunnel_opts();
                let q = 0.5 * o.rho * o.speed * o.speed;
                let area = samples.iter().filter(|s| s.cd.is_finite() && s.cd.abs() > 1e-12 && s.force[0].is_finite()).map(|s| s.force[0] / (q * s.cd)).find(|a| a.is_finite() && *a > 0.0);
                (fx.is_some() && q > 0.0).then_some(()).and(area).map(|a| ReportContext::new(o.rho, o.speed, a, a.sqrt()))
            }
        };
        let read = case.residual_normalisation();
        let residuals = fluidcraft_case::results::read_residuals(dir).map(|v| v.iter().map(|l| crate::run::ResidualRow::of_line(l, read)).collect()).unwrap_or_default();
        let recorder = Recorder::stored(&case, taken);
        let boundaries = manifest.post_file(None).map(|p| BoundaryValues::beside(&dir.join(&p.file))).filter(|f| f.is_file());
        Ok(StoredRun { dir: dir.to_path_buf(), manifest, case, samples, ctx, panels: None, residuals, recorder, boundaries, given: 0 })
    }

    /// Read its values as the reports of `case` ask for them, the case it is a run of as that is
    /// now: those of a derived part from before it was moved, or of a field function from before it
    /// was changed, are put aside, and are back when it is put back.
    pub fn follow(&mut self, case: &Case) {
        let case = case.as_run(&self.case);
        self.given += usize::from(self.recorder.take(&case, &case.reports_with_parameters(), &mut self.samples));
    }

    /// What the reports of `case` ask for that the run has no value of at its end, where what it saved
    /// then can give it, and the file of its fields.
    pub fn lacking(&self, case: &Case) -> Option<(Lacking, std::path::PathBuf)> {
        let last = self.samples.last()?;
        let saved = self.manifest.post_file(None).filter(|p| p.step >= last.step as u64)?;
        let reports = case.as_run(&self.case).reports_with_parameters();
        Some((self.recorder.lacking(&reports, last, self.boundaries.as_ref())?, self.dir.join(&saved.file)))
    }

    /// Give its last sample the values that were lacking.
    pub fn give(&mut self, values: Vec<(Slot, f64)>) {
        if let Some(last) = self.samples.last_mut() {
            values.into_iter().for_each(|(slot, v)| slot.put(last, v));
            self.given += 1;
        }
    }

    /// It as the reports of `case` read it ([`StoredRun::follow`]), with what was lacking.
    pub fn read_by(mut self, case: &Case) -> StoredRun {
        self.follow(case);
        if let Some((lacking, file)) = self.lacking(case) {
            if let Ok(saved) = crate::fields::read_post(&file) {
                self.give(lacking.from(&saved));
            }
        }
        self
    }

    /// With the hull panel pressures (`panels.csv`) read, for the report's panel section; studies,
    /// which only need the goals, do without them.
    pub fn with_records(mut self) -> StoredRun {
        self.panels = fluidcraft_case::results::read_panels(&self.dir).ok();
        self
    }

    /// Run `n` (or the latest) of an output folder.
    pub fn find(output: &Path, n: Option<u32>) -> Result<StoredRun, String> {
        let runs = fluidcraft_case::results::list(output);
        let (n, dir) = match n {
            Some(n) => runs.into_iter().find(|r| r.0 == n).ok_or_else(|| format!("no run {n} in {}", output.display()))?,
            None => runs.into_iter().last().ok_or_else(|| format!("no runs in {} yet", output.display()))?,
        };
        let mut st = StoredRun::load(&dir)?;
        // (one from before its case was saved can have another number here than in its own folder)
        st.manifest.run = n;
        Ok(st)
    }

    pub fn run_data(&self) -> RunData<'_> {
        let m = &self.manifest;
        let wall = m.finished_ms.map_or(0.0, |f| f.saturating_sub(m.started_ms) as f64 / 1000.0);
        RunData {
            state: m.state.clone(),
            reason: m.reason.clone(),
            samples: &self.samples,
            ctx: self.ctx,
            wall_s: wall,
            device: m.device.clone(),
            stored: Some(self.dir.display().to_string()),
            panels: self.panels.as_ref(),
            residuals: &self.residuals,
            summary: &m.summary,
            energy_spot: m.energy_spot.as_ref(),
            other_parts: crate::runs::parts_changed_since(&self.case, m.shape.as_deref()),
            other_version: m.fluidcraft_version != env!("CARGO_PKG_VERSION"),
        }
    }

    /// The window mean of every report of the stored case (what studies compare).
    pub fn goal_means(&self) -> std::collections::BTreeMap<String, f64> {
        let Some(ctx) = self.ctx else { return Default::default() };
        let t: Vec<f64> = self.samples.iter().map(|x| x.time).collect();
        let reports = self.case.reports_with_parameters();
        let series = fluidcraft::reports::Series::new(&reports, &self.samples, &ctx);
        self.case
            .reports
            .iter()
            .filter_map(|rep| {
                // (by name: `reports` also has one for each surface of a report split by surface)
                let y = series.of(&rep.name)?;
                GoalStats::of(&t, &y, ConvergenceRule::default()).mean.map(|m| (rep.name.clone(), m))
            })
            .collect()
    }
}

/// Everything [`build`] reads.
pub struct Inputs<'a> {
    pub case: &'a Case,
    pub case_path: Option<&'a Path>,
    /// Bounding-box size of the part in file units, when one is loaded.
    pub part_size: Option<[f64; 3]>,
    pub run: Option<RunData<'a>>,
    pub figures: Vec<Figure>,
    pub lang: Lang,
    pub title: Option<String>,
    /// Plots left out of the report by name (those unticked in the case as it is now, which may
    /// differ from the case a stored run kept).
    pub hidden_plots: Vec<String>,
    /// The numerical uncertainty that runs on other meshes give, where there are any; the main
    /// value's first.
    pub uncertainty: Vec<Estimate>,
}

fn src_of<T: PartialEq>(v: T, default: T) -> Source {
    if v == default {
        source::default()
    } else {
        Source::User
    }
}

/// A number in `unit`, in the unit preferred for its kind: "36.00 km/h".
fn preferred(v: f64, unit: &str) -> String {
    let (v, unit) = shown(v, unit);
    format!("{} {unit}", num(v))
}

/// The settings the run used, with their sources.
pub fn settings(case: &Case, part_size: Option<[f64; 3]>, nb: bool) -> Vec<Setting> {
    let d = TunnelOpts::default();
    let o = case.tunnel_opts();
    let (phys, mesh, solver, run) = if nb { ("Fysikk", "Mesh", "Løser", "Kjøring") } else { ("Physics", "Mesh", "Solver", "Run") };
    let (speed, speed_unit) = shown(o.speed, "m/s");
    let mut v = vec![Setting::new(phys, if nb { "Innløpshastighet" } else { "Inlet speed" }, num(speed), speed_unit, src_of(o.speed, d.speed))];
    // the fluids are the setup's materials: the library's as they are (the default), else yours
    let fluids = crate::described::materials(case);
    for m in &fluids {
        let of = |name: &str| if fluids.len() > 1 { format!("{name}, {}", m.name) } else { name.to_string() };
        let src = if fluidcraft_case::setup::material(&m.name).is_some_and(|l| l.density == m.density && l.viscosity == m.viscosity) { source::default() } else { Source::User };
        if fluids.len() == 1 {
            v.push(Setting::new(phys, if nb { "Fluid (materiale)" } else { "Fluid (material)" }, m.name.clone(), "", src.clone()));
        }
        v.push(Setting::new(phys, &of(if nb { "Tetthet" } else { "Density" }), num(m.density), "kg/m³", src.clone()));
        v.push(Setting::new(phys, &of(if nb { "Dynamisk viskositet" } else { "Dynamic viscosity" }), num(m.viscosity), "Pa·s", src.clone()));
        v.push(Setting::new(phys, &of(if nb { "Kinematisk viskositet" } else { "Kinematic viscosity" }), num(m.nu()), "m²/s", src));
    }
    if fluids.is_empty() {
        v.push(Setting::new(phys, if nb { "Kinematisk viskositet" } else { "Kinematic viscosity" }, num(o.nu), "m²/s", src_of(o.nu, d.nu)));
        v.push(Setting::new(phys, if nb { "Tetthet" } else { "Density" }, num(o.rho), "kg/m³", src_of(o.rho, d.rho)));
    }
    // (parts that are objects of the case each have a unit of their own)
    if !o.stl.as_os_str().is_empty() {
        v.push(Setting::new(phys, if nb { "Skala fra STL til meter" } else { "Scale from STL to metres" }, num(o.scale), "", src_of(o.scale, d.scale)));
    }
    // (the finite-volume solvers start as the physics says, which `crate::described` tells)
    if matches!(case.solver.method, SolverMethod::Lbm { .. }) {
        let init = match o.init.mode {
            InitMode::Rest => "rest",
            InitMode::Freestream => "freestream",
            InitMode::Precursor => "precursor",
        };
        v.push(Setting::new(run, if nb { "Startfelt" } else { "Initial field" }, init, "", src_of(o.init.mode, d.init.mode)));
        if o.init.disturbance > 0.0 {
            let (name, share) = (if nb { "Forstyrrelse ved start" } else { "Start disturbance" }, 100.0 * o.init.disturbance);
            v.push(Setting::new(run, name, num(share), "%", src_of(o.init.disturbance, fluidcraft::tunnel::START_DISTURBANCE)));
        }
    }
    match &case.solver.method {
        SolverMethod::Lbm { collision, gpu } => {
            v.push(Setting::new(solver, if nb { "Metode" } else { "Method" }, format!("Lattice Boltzmann, {}", collision_name(*collision)), "", src_of(*collision, d.collision)));
            v.push(Setting::new(solver, if nb { "Enhet" } else { "Device" }, if *gpu { "GPU" } else { "CPU" }, "", src_of(*gpu, true)));
            v.push(Setting::new(mesh, if nb { "Celler over parten" } else { "Cells across the part" }, o.cells.to_string(), "", src_of(o.cells, d.cells)).help(if nb {
                "Antall celler over partens største frontmål; styrer oppløsningen."
            } else {
                "Cells across the part's largest frontal dimension; sets the resolution."
            }));
        }
        _ => v.push(Setting::new(solver, if nb { "Metode" } else { "Method" }, crate::described::solver(case, nb), "", Source::User)),
    }
    // (a criterion of another kind of run, such as the flow-throughs of a steady one, ended nothing)
    let kind = case.solver.method.run_kind();
    for c in case.stopping.iter().filter(|c| c.enabled && c.kind.applies_to(kind)) {
        let logic = if c.logic == Logic::And { " (AND)" } else { "" };
        v.push(Setting::new(run, if nb { "Stoppkriterium" } else { "Stopping criterion" }, format!("{}{logic}", crate::described::stops(&c.kind, kind, nb)), "", Source::User));
    }
    let Some(size) = part_size else { return v };
    if !matches!(case.solver.method, SolverMethod::Lbm { .. }) {
        return v;
    }
    let size = size.map(|x| x * o.scale);
    let l = size[1].max(size[2]);
    let grids = grids_of(size, &o);
    // (the finest cells are at the part, and only the largest go from end to end of the tunnel)
    let (coarsest, dx) = (grids[0], grids[grids.len() - 1].dx);
    let (dims, long) = (coarsest.dims(), coarsest.nx as f64 * coarsest.dx);
    let cells = level_cells(&grids).0;
    let re = o.speed * l / o.nu;
    let u_lat = lattice_speed(&o, size);
    let tau = 3.0 * u_lat * o.cells as f64 / re.max(1e-30) + 0.5;
    let dt = dx * u_lat / o.speed;
    let s = |k: &'static str, x: f64| (k, num(x));
    v.push(Setting::new(
        phys,
        if nb { "Referanselengde" } else { "Reference length" },
        num(l),
        "m",
        source::auto(
            "geometry.reference_length",
            if nb { "største frontmål av parten (bredde eller høyde)" } else { "largest frontal dimension of the part (width or height)" },
            &[("width", num(size[1])), ("height", num(size[2]))],
        ),
    ));
    v.push(Setting::new(
        phys,
        if nb { "Reynoldstall" } else { "Reynolds number" },
        num(re),
        "",
        source::auto("flow.reynolds", "Re = U·L/ν", &[s("U", o.speed), s("L", l), s("ν", o.nu)]),
    ));
    v.push(Setting::new(
        mesh,
        if nb { "Cellestørrelse" } else { "Cell size" },
        num(dx),
        "m",
        source::auto("lbm.cell_size", "Δx = L / cells", &[s("L", l), ("cells", o.cells.to_string())]),
    ));
    v.push(Setting::new(
        mesh,
        if nb { "Gitter" } else { "Grid" },
        match (grids.len(), nb) {
            (1, _) => format!("{} × {} × {} = {} {}", dims[0], dims[1], dims[2], cells, if nb { "celler" } else { "cells" }),
            (2, true) => format!(
                "{} × {} × {} celler på {} og én boks med finere celler rundt parten, {} celler til sammen",
                dims[0],
                dims[1],
                dims[2],
                written(coarsest.dx, "m", num),
                cells
            ),
            (n, true) => format!(
                "{} × {} × {} celler på {} og {} bokser med finere celler inni hverandre rundt parten, {} celler til sammen",
                dims[0],
                dims[1],
                dims[2],
                written(coarsest.dx, "m", num),
                n - 1,
                cells
            ),
            (2, false) => {
                format!("{} × {} × {} cells of {} and a box of finer cells round the part, {} cells together", dims[0], dims[1], dims[2], written(coarsest.dx, "m", num), cells)
            }
            (n, false) => format!(
                "{} × {} × {} cells of {} and {} boxes of finer cells inside each other round the part, {} cells together",
                dims[0],
                dims[1],
                dims[2],
                written(coarsest.dx, "m", num),
                n - 1,
                cells
            ),
        },
        "",
        source::auto(
            "lbm.tunnel_layout",
            if nb { "tunnel rundt parten: 2 L oppstrøms, 5 L nedstrøms, 1,5 L til sidene" } else { "tunnel around the part: 2 L upstream, 5 L downstream, 1.5 L to the sides" },
            &[s("L", l), s("Δx", coarsest.dx)],
        ),
    ));
    v.push(Setting::new(
        mesh,
        if nb { "Minne" } else { "Memory" },
        num(memory_of(cells, &o) as f64 / 1e9),
        "GB",
        source::auto(
            "lbm.memory",
            if nb { "celler × bytes per celle for kollisjonsmodellen og presisjonen" } else { "cells × bytes per cell of the collision model and precision" },
            &[("cells", cells.to_string()), ("bytes/cell", bytes_per_cell(o.collision, o.precision).to_string())],
        ),
    ));
    v.push(Setting::new(
        solver,
        if nb { "Tidssteg" } else { "Time step" },
        num(dt),
        "s",
        source::auto(
            "lbm.time_step",
            // (a wind that is faster high up slows it down, or a physics zone: src/zones.rs, or a wall that moves: src/moving.rs)
            match (nb, u_lat < U_LAT) {
                (true, true) if u_lat < lattice_speed(&TunnelOpts { moving: vec![], ..o.clone() }, size) => {
                    format!("Δt = Δx · u_lat / U, med gitterhastighet u_lat = {u_lat:.4}, lavere enn 0,05 fordi en vegg beveger seg mer enn dobbelt så fort som strømmen").replace("0.0", "0,0")
                }
                (false, true) if u_lat < lattice_speed(&TunnelOpts { moving: vec![], ..o.clone() }, size) => {
                    format!("Δt = Δx · u_lat / U, with lattice speed u_lat = {u_lat:.4}, below 0.05 because a wall moves more than twice as fast as the flow")
                }
                (true, true) if u_lat < lattice_speed(&TunnelOpts { zones: vec![], ..o.clone() }, size) => {
                    format!("Δt = Δx · u_lat / U, med gitterhastighet u_lat = {u_lat:.4}, lavere enn 0,05 fordi en fysikksone gir en rask stråle eller holder igjen hele strømmen").replace("0.0", "0,0")
                }
                (false, true) if u_lat < lattice_speed(&TunnelOpts { zones: vec![], ..o.clone() }, size) => {
                    format!("Δt = Δx · u_lat / U, with lattice speed u_lat = {u_lat:.4}, below 0.05 because a physics zone makes a fast jet or holds the whole flow back")
                }
                (true, false) => "Δt = Δx · u_lat / U, med gitterhastighet u_lat = 0,05 (Mach ≈ 0,09 i gitteret)".to_string(),
                (false, false) => "Δt = Δx · u_lat / U, with lattice speed u_lat = 0.05 (lattice Mach ≈ 0.09)".to_string(),
                (true, true) => format!("Δt = Δx · u_lat / U, med gitterhastighet u_lat = {u_lat:.3}, lavere enn 0,05 fordi vindprofilen er raskere høyt oppe").replace("0.0", "0,0"),
                (false, true) => format!("Δt = Δx · u_lat / U, with lattice speed u_lat = {u_lat:.3}, below 0.05 because the wind profile is faster high up"),
            },
            &[s("Δx", dx), s("U", o.speed)],
        ),
    ));
    v.push(Setting::new(
        solver,
        if nb { "Turbulens" } else { "Turbulence" },
        if fluidcraft::tunnel::takes_les(tau) {
            fluidcraft::tunnel::les_name(&o)
        } else if nb {
            "ingen (laminær, oppløst)"
        } else {
            "none (laminar, resolved)"
        },
        "",
        source::auto(
            "lbm.les_switch",
            if nb {
                "LES slås på når relaksasjonstiden τ < 0,51 (gitteret oppløser ikke Reynoldstallet)"
            } else {
                "LES is switched on when the relaxation time τ < 0.51 (the grid does not resolve the Reynolds number)"
            },
            &[("τ", format!("{tau:.4}")), s("Re", re), ("cells", o.cells.to_string())],
        ),
    ));
    if fluidcraft::tunnel::takes_les(tau) {
        use fluidcraft_case::setup::WallTreatment;
        v.push(Setting::new(
            solver,
            if nb { "Friksjon på vegger" } else { "Friction of the walls" },
            match (fluidcraft::tunnel::takes_law(o.wall_treatment, tau, re), nb) {
                (true, true) => "veggloven",
                (true, false) => "law of the wall",
                (false, true) => "fra rutene (veggen holder lufta fast)",
                (false, false) => "from the cells (the wall holds the fluid)",
            },
            "",
            match o.wall_treatment {
                WallTreatment::AllYPlus => source::auto(
                    "lbm.wall_law",
                    if nb {
                        "veggloven brukes når Re ≥ 500 000 (veggbehandling: alle y+)"
                    } else {
                        "the law of the wall is taken where Re ≥ 500 000 (wall treatment: all y+)"
                    },
                    &[s("Re", re)],
                ),
                _ => Source::User,
            },
        ));
    }
    v.push(Setting::new(
        run,
        if nb { "Gjennomstrømningstid" } else { "Flow-through time" },
        num(long / o.speed),
        "s",
        source::auto("tunnel.flow_through_time", if nb { "tunnellengde / U" } else { "tunnel length / U" }, &[s("length", long), s("U", o.speed)]),
    ));
    v
}

/// What report `r` measures, in words, with the named surfaces it is taken on (`section`: of the
/// section of a 2D case, whose coefficients divide by chord × thickness).
fn definition(r: &fluidcraft::case::Report, section: bool, nb: bool) -> String {
    let base = kind_definition(&r.kind, section, nb);
    if r.surface_load().is_none() {
        return base;
    }
    let on = r.surfaces.join(", ");
    match r.kind {
        ReportKind::Force { .. } if nb => base.replacen("kraft på parten", &format!("kraft på {on}"), 1),
        ReportKind::Force { .. } => base.replacen("force on the part", &format!("force on {on}"), 1),
        _ if nb => format!("{base}, på {on}"),
        _ => format!("{base}, on {on}"),
    }
}

/// The words of the program for a statistic, a kind of pressure or what a run measures of itself,
/// in Norwegian.
fn in_norwegian(label: &str) -> String {
    let word = match label {
        "Area average" => "arealmiddel",
        "Mass flow average" => "massestrømsmiddel",
        "Mass flow" => "massestrøm",
        "Volume flow" => "volumstrøm",
        "Maximum" => "maksimum",
        "Standard deviation" => "standardavvik",
        "Uniformity index" => "jevnhetsindeks",
        "Area" => "areal",
        "Volume average" => "volummiddel",
        "Mass average" => "massemiddel",
        "Volume integral" => "volumintegral",
        "Mass integral" => "masseintegral",
        "Volume" => "volum",
        "Mass" => "masse",
        "Mean" => "middelverdi",
        "Total pressure" => "totaltrykk",
        "Static pressure" => "statisk trykk",
        "Cell count" => "antall celler",
        "Step time" => "tid per steg",
        "Elapsed time" => "klokketid",
        "Memory" => "minnebruk",
        same => return same.to_lowercase(),
    };
    word.into()
}

fn kind_definition(k: &ReportKind, section: bool, nb: bool) -> String {
    let word = |label: &str| if nb { in_norwegian(label) } else { label.to_lowercase() };
    let dir = |d: &[f64; 3]| fluidcraft::case::axis_name(*d).map(String::from).unwrap_or_else(|| format!("({}, {}, {})", num(d[0]), num(d[1]), num(d[2])));
    // the reference values a coefficient divides by: its own where it sets them
    let area = |a: &RefArea| match a {
        RefArea::Auto if section => if nb { "A = korde × tykkelse" } else { "A = chord × thickness" }.to_string(),
        RefArea::Auto if nb => "A = frontareal langs X".to_string(),
        RefArea::Auto => "A = frontal area along X".to_string(),
        RefArea::Value(a) => format!("A = {}", preferred(*a, "m²")),
        RefArea::Report { report } if nb => format!("A = rapporten «{report}»"),
        RefArea::Report { report } => format!("A = report \"{report}\""),
    };
    let flow = |speed: &Option<f64>, density: &Option<f64>| {
        let mut s = String::new();
        if let Some(u) = speed {
            s += &format!(", U = {}", preferred(*u, "m/s"));
        }
        if let Some(r) = density {
            s += &format!(", ρ = {} kg/m³", num(*r));
        }
        s
    };
    match k {
        ReportKind::Force { direction } => {
            if nb {
                format!("kraft på parten langs {}", dir(direction))
            } else {
                format!("force on the part along {}", dir(direction))
            }
        }
        ReportKind::ForceCoefficient { direction, reference_area, reference_speed, reference_density } => {
            let a = format!("{}{}", area(reference_area), flow(reference_speed, reference_density));
            if nb {
                format!("kraft langs {} / (½ ρ U² A), {a}", dir(direction))
            } else {
                format!("force along {} / (½ ρ U² A), {a}", dir(direction))
            }
        }
        ReportKind::Probe { at, quantity, field, at_part, .. } => {
            let p = match at_part {
                Some(part) => format!("\"{part}\""),
                None => point(*at, "m", num),
            };
            let what = field.as_ref().map_or_else(|| quantity.label().to_lowercase(), |f| f.label().to_lowercase());
            if nb {
                format!("{what} i punktet {p}")
            } else {
                format!("{what} at the point {p}")
            }
        }
        ReportKind::CentreOfPressure { direction, plane, .. } => {
            if nb {
                format!("angrepspunktet for kraften langs {} i planet {} = {}", dir(direction), plane.axis.label(), written(plane.value, "m", num))
            } else {
                format!("centre of pressure of the force along {} on the plane {} = {}", dir(direction), plane.axis.label(), written(plane.value, "m", num))
            }
        }
        ReportKind::Volume { statistic, field, parts, .. } => {
            let of = if statistic.uses_field() { format!(" {} {}", if nb { "av" } else { "of" }, field.label()) } else { String::new() };
            format!("{}{of} {} {}", word(statistic.label()), if nb { "i" } else { "in" }, parts.join(", "))
        }
        ReportKind::System { quantity } => format!("{} {}", if nb { "kjøringens" } else { "the run's" }, word(quantity.label())),
        ReportKind::Moment { axis, about } => {
            let p = point(*about, "m", num);
            if nb {
                format!("moment om {} gjennom {p}", dir(axis))
            } else {
                format!("moment about {} through {p}", dir(axis))
            }
        }
        ReportKind::MomentCoefficient { axis, about, reference_area, reference_length, reference_speed, reference_density } => {
            let p = point(*about, "m", num);
            let a = area(reference_area);
            let l = match (reference_length, section, nb) {
                (Some(l), ..) => format!("L = {}", written(*l, "m", num)),
                (None, true, true) => "L = korden".into(),
                (None, true, false) => "L = the chord".into(),
                (None, false, true) => "L = referanselengde".into(),
                (None, false, false) => "L = reference length".into(),
            };
            let q = flow(reference_speed, reference_density);
            if nb {
                format!("moment om {} gjennom {p} / (½ ρ U² A L), {a}, {l}{q}", dir(axis))
            } else {
                format!("moment about {} through {p} / (½ ρ U² A L), {a}, {l}{q}", dir(axis))
            }
        }
        ReportKind::CourantMax | ReportKind::CourantMean => {
            let word = if matches!(k, ReportKind::CourantMax) { ("største", "largest") } else { ("midlere", "mean") };
            if nb {
                format!("{} Courant-tall i cellene, hvert steg (kjøringer i tid)", word.0)
            } else {
                format!("{} Courant number of the cells at each step (runs in time)", word.1)
            }
        }
        ReportKind::FrontalArea { normal } => {
            if nb {
                format!("projisert areal av parten langs {}", dir(normal))
            } else {
                format!("projected area of the part along {}", dir(normal))
            }
        }
        ReportKind::Surface { statistic, field, parts, .. } => {
            let of = if statistic.uses_field() { format!(" {} {}", if nb { "av" } else { "of" }, field.label()) } else { String::new() };
            format!("{}{of} {} {}", word(statistic.label()), if nb { "på" } else { "on" }, parts.join(", "))
        }
        ReportKind::Expression { expression, .. } => format!("{} {expression}", if nb { "uttrykket" } else { "the expression" }),
        ReportKind::Statistic { of, statistic, window, .. } => {
            if nb {
                let over = match window {
                    Window::All => "alle målingene".into(),
                    Window::LastSamples(n) => format!("de siste {n} målingene"),
                    Window::LastTime(t) => format!("de siste {t} s"),
                    Window::SinceStep(k) => format!("målingene fra steg {k}"),
                    Window::SinceTime(t) => format!("målingene fra {t} s"),
                };
                format!("{} av \"{of}\" over {over}", word(statistic.label()))
            } else {
                format!("{} of \"{of}\" over {}", word(statistic.label()), window.describe())
            }
        }
        ReportKind::PressureDrop { from, to, pressure, weighting } => {
            let side = |v: &Vec<String>, auto: &str| if v.is_empty() { auto.to_string() } else { v.join(", ") };
            let (inlets, outlets) = if nb { ("innløpene", "utløpene") } else { ("the inlets", "the outlets") };
            if nb {
                format!("fall i {} fra {} til {} ({})", word(pressure.label()), side(from, inlets), side(to, outlets), word(weighting.label()))
            } else {
                format!("drop in {} from {} to {} ({})", word(pressure.label()), side(from, inlets), side(to, outlets), word(weighting.label()))
            }
        }
    }
}

/// The report of the case and its run.
pub fn build(i: Inputs) -> Report {
    let nb = i.lang == Lang::Nb;
    let c = i.case;
    let stamp = stamp(c, i.case_path);
    // the case by the name of its file, as the report on a study of it has it, or by that of its part
    let called = i.case_path.and_then(case_name).or_else(|| crate::described::names_of_parts(c).into_iter().next());
    let title = i.title.clone().unwrap_or_else(|| {
        let base = if nb { "Simuleringsrapport" } else { "Simulation report" };
        called.map_or_else(|| base.into(), |name| format!("{base}: {name}"))
    });

    // (parts that were changed since the run are not the ones it had)
    let (other_parts, other_version) = i.run.as_ref().map_or((false, false), |r| (r.other_parts, r.other_version));
    let parts = (!other_parts).then(|| crate::session::case_part_geometry(c)).flatten();
    let cells = i.run.as_ref().and_then(|r| crate::fv::cells_of(r.summary));
    let summary = crate::described::key_facts(c, parts.as_deref(), cells, nb);

    let kind = c.solver.method.run_kind();
    let steady = kind == RunKind::Steady;
    let mut goals = vec![];
    // the reports made after the run: one value does not tell whether the run has settled
    let mut made_after: Vec<String> = vec![];
    let mut plots = vec![];
    let mut run_info = RunInfo { state: t(i.lang, "not_run").into(), ..Default::default() };
    let wrong = i.run.as_ref().filter(|r| r.state != "running").and_then(|r| r.energy_spot);
    if let Some(r) = &i.run {
        run_info = RunInfo {
            state: r.state.clone(),
            reason: r.reason.as_ref().map(|why| ended_by(c, why, nb)),
            wrong: wrong.is_some(),
            steps: r.samples.last().map_or(0, |s| s.step),
            steady,
            simulated_time_s: r.samples.last().map_or(0.0, |s| s.time),
            wall_time_s: r.wall_s,
            device: ran_on(&r.device),
            stored: r.stored.as_ref().map(|p| page_path(Path::new(p))),
        };
        if let Some(ctx) = r.ctx {
            let at: Vec<f64> = r.samples.iter().map(|s| if steady { s.step as f64 } else { s.time }).collect();
            let reports = c.reports_with_parameters();
            let series = fluidcraft::reports::Series::new(&reports, r.samples, &ctx);
            // the values, and whether they have settled, as Studio's report table has them
            let mut rows = crate::report_table::rows(&reports, r.samples, Some(&ctx), "", End::of(kind, &c.stopping, r.reason.as_deref()));
            let going = r.state == "running";
            // while the run goes, it is the first sample of a report added now
            rows.iter_mut().for_each(|x| x.made_after &= !going);
            made_after = rows.iter().filter(|x| x.made_after).map(|x| x.name.clone()).collect();
            // what the run was mostly made for comes first, as in Studio's answer; a report split by
            // surface has a row for each surface right under it
            let lead = crate::report_table::answer(c, &rows, going, None).map_or(vec![], |a| a.values);
            let mut place = 0;
            let mut found = vec![];
            for (i, (rep, row)) in reports.iter().zip(&rows).enumerate() {
                let detail = c.reports.by_name(&rep.name).is_none();
                if !detail {
                    place = lead.iter().position(|f| f.report == rep.name).unwrap_or(lead.len());
                }
                // in the report's display unit
                let shown = fluidcraft::case::shown_as(&reports, rep);
                let y: Vec<f64> = series.at(i).iter().map(|v| shown.of(*v)).collect();
                let (light, mut standing) = standing(rep, row, going, kind, nb);
                if lead.first().is_some_and(|f| f.report == rep.name) {
                    let over = crate::report_table::over(c, row).map(|o| o.in_words(nb));
                    let divided = crate::report_table::divided(c, &rows).map(|d| crate::report_table::divided_in_words(&d, nb));
                    for more in over.into_iter().chain(divided) {
                        standing.sentence = format!("{} {more}.", standing.sentence);
                    }
                }
                let [latest, mean, min, max] = [row.latest, row.mean, row.min, row.max].map(|v| v.map(|v| row.read(v)));
                let stats = GoalStats { latest, mean, min, max, light, ..GoalStats::of(&at, &y, ConvergenceRule::default()) };
                let definition = if detail { String::new() } else { definition(rep, ctx.section, nb) };
                found.push((place, Goal { name: rep.name.clone(), unit: shown.unit, definition, stats, transient: false, detail, standing: Some(standing) }));
            }
            found.sort_by_key(|(place, _)| *place);
            goals = found.into_iter().map(|(_, g)| g).collect();
            // the plots as Studio and plot.render draw them: their style, a second axis for a
            // report in another unit (XY plots are drawn from fields, which report.html adds)
            for m in c.monitors.iter().filter(|m| m.xy.is_none() && m.histogram.is_none() && m.in_report && !i.hidden_plots.contains(&m.name)) {
                // a steady run's plots count iterations
                let mut plot = crate::plots::monitor_plot(c, m, kind, r.samples, Some(&ctx), r.residuals);
                if nb {
                    plot.x_label = match m.x_axis {
                        _ if steady => "iterasjon",
                        XAxis::Step => "tidssteg",
                        XAxis::Time => "tid [s]",
                    }
                    .into();
                }
                plots.push(plot);
            }
        }
    }

    let mut findings: Vec<Finding> =
        c.check().into_iter().map(|is| Finding { severity: if is.error { Severity::Error } else { Severity::Warning }, message: is.message, fix: None }).collect();
    findings.extend(wrong.map(|e| wrong_finding(e, nb)));
    findings.extend(other_parts.then(|| parts_changed_finding(nb)));
    findings.extend(mach_finding(c, nb));
    // what the run itself noted when it was set up
    let noted = i.run.iter().flat_map(|r| crate::fv::notes_of(r.summary));
    findings.extend(noted.map(|n| Finding { severity: Severity::Info, message: n.into(), fix: None }));
    for (g, x) in goals.iter().filter(|g| g.stats.light == Light::Red && !g.detail).filter_map(|g| Some((g, g.standing.as_ref()?))) {
        findings.push(Finding {
            severity: Severity::Warning,
            message: if nb { format!("«{}»: {}", g.name, x.sentence) } else { format!("\u{201c}{}\u{201d}: {}", g.name, x.sentence) },
            fix: Some(
                match (steady, nb) {
                    (true, false) => "Run more iterations, or add a \u{201c}report converged\u{201d} stopping criterion.",
                    (false, false) => "Run longer (more flow-throughs), or add a \u{201c}report converged\u{201d} stopping criterion.",
                    (true, true) => "Kjør flere iterasjoner, eller legg til et stoppkriterium «rapport konvergert».",
                    (false, true) => "Kjør lenger (flere gjennomstrømninger), eller legg til et stoppkriterium «rapport konvergert».",
                }
                .into(),
            ),
        });
    }

    // hull panel pressures, from the pressures the run recorded on the case's panels
    let (panels, panel_findings) = i.run.as_ref().map_or((None, vec![]), |r| panel_section(c, r, nb));
    findings.extend(panel_findings);

    // how far to trust it, by a rule that is printed with it
    let of_the_flow = |g: &&Goal| c.reports.by_name(&g.name).is_some_and(|r| !r.of_the_run());
    let results: Vec<&Goal> = goals.iter().filter(|g| g.stats.latest.is_some() && of_the_flow(g) && !made_after.contains(&g.name)).collect();
    let (fidelity, notices) = trust(c, &run_info, wrong, &results, Studied::by(&i.uncertainty), nb);

    // advice set aside on purpose, by the rule's own title
    let accepted = c
        .accepted
        .iter()
        .map(|a| Accepted {
            advice: fluidcraft_advisor::rule(&a.rule).map_or(a.rule.as_str(), |r| r.title).into(),
            at: a.node.0.rsplit('/').next().unwrap_or_default().into(),
            reason: a.reason.clone(),
        })
        .collect();

    Report {
        title,
        lang: i.lang,
        fidelity,
        notices,
        stamp,
        run: run_info,
        run_details: i.run.as_ref().map(|r| run_details(c, r, nb)),
        summary,
        described: crate::described::groups(c, nb),
        settings: [settings(c, i.part_size, nb), crate::described::sources(c, !(other_parts || other_version), nb)].concat(),
        goals,
        plots,
        figures: i.figures,
        findings,
        accepted,
        panels,
        health: vec![],
        resolution: resolution(c, i.part_size, None, nb),
        uncertainty: i.uncertainty,
    }
}

/// A value and where it stands at the end of the run, with its light, as Studio's answer and its
/// report table give them ([`crate::report_table`]); `going`: the run is not there yet.
fn standing(rep: &fluidcraft::case::Report, r: &Row, going: bool, kind: RunKind, nb: bool) -> (Light, Standing) {
    use crate::report_table::{about_zero, at_a_glance, constant, in_words, moves_by, trend_words, GEOMETRY};
    let say = |light, short: &str, sentence: &str| (light, Standing { value: at_a_glance(r).unwrap_or_else(|| "–".into()), short: short.into(), sentence: sentence.into() });
    let words = |en: &'static str, no: &'static str| if nb { no } else { en };
    if r.source == GEOMETRY {
        return say(Light::Green, words("from the geometry", "fra geometrien"), words("From the geometry: it needs no run.", "Fra geometrien: den trenger ingen kjøring."));
    }
    if r.latest.is_none() {
        return say(Light::Grey, words("no value", "ingen verdi"), words("The run gave no value for it at its end.", "Kjøringen ga ingen verdi for den ved slutten."));
    }
    if rep.of_the_run() {
        return say(Light::Grey, words("of the run", "om kjøringen"), words("About the run itself: nothing to settle.", "Om selve kjøringen: ingenting som skal sette seg."));
    }
    if going {
        return say(Light::Grey, words("so far", "så langt"), words("So far: the run is not at its end yet.", "Så langt: kjøringen er ikke ferdig ennå."));
    }
    let light = match r.trend {
        Some(Trend::Settled) => Light::Green,
        Some(_) if about_zero(r).is_some() => Light::Green,
        // a run in time may swing as long as its mean stays: the mean is its value
        Some(Trend::Swings) if kind != RunKind::Steady => Light::Green,
        Some(Trend::Changing) if r.moves.is_none_or(|m| m > ConvergenceRule::default().yellow) => Light::Red,
        Some(_) => Light::Yellow,
        None if constant(r) => return say(Light::Green, words("constant", "konstant"), words("The same at every step.", "Den samme i hvert steg.")),
        None if r.made_after => {
            let (en, no) = (
                "Made or changed after the run: this is its value in the flow the run ended with.",
                "Laget eller endret etter kjøringen: dette er verdien i strømningen kjøringen sluttet med.",
            );
            return say(Light::Grey, words("made after the run", "laget etter kjøringen"), words(en, no));
        }
        None => {
            return say(Light::Grey, words("too few steps", "for få steg"), words("Too few steps to tell whether it has settled.", "For få steg til å si om den har satt seg."))
        }
    };
    if !nb {
        return say(light, &trend_words(r), &in_words(r, false));
    }
    let by = moves_by(r).unwrap_or_default().replace("less than", "mindre enn").replace('.', ",");
    let over = r.over.map_or_else(|| "den siste femdelen av kjøringen".into(), |n| format!("de siste {n} iterasjonene"));
    match r.trend {
        Some(Trend::Settled) => {
            let beside = r.about_zero_beside.as_ref().map(|load| format!("Har satt seg, omtrent null: over {over} flyttet den seg {by} av «{load}»."));
            say(light, "har satt seg", &beside.unwrap_or_else(|| format!("Har satt seg: den flyttet seg {by} over {over}.")))
        }
        _ if about_zero(r).is_some() => say(light, "omtrent null", &format!("Omtrent null: over {over} flyttet den seg {by} av «{}».", about_zero(r).unwrap_or_default())),
        Some(Trend::Swings) => say(light, &format!("svinger med {by}"), &format!("Svinger med {by} og setter seg ikke på én verdi: dette er middelverdien.")),
        _ => match r.settling.as_ref().and_then(|s| s.rest).filter(|_| r.rest.is_some()) {
            Some((axis, moves)) => {
                let (axis, moves) = (["X", "Y", "Z"][axis], format!("{:.1}", 100.0 * moves).replace('.', ","));
                say(light, "endrer seg fortsatt", &format!("Har ikke satt seg: den står stille, men kraften langs {axis} flyttet seg {moves} % av hele kraften over {over}."))
            }
            None => say(light, "endrer seg fortsatt", &format!("Har ikke satt seg: den flyttet seg fortsatt {by} over {over}.")),
        },
    }
}

/// Who made a report on case `c` of the file `case_path`, and from what: the case and the files its parts are read from.
pub(crate) fn stamp(c: &Case, case_path: Option<&Path>) -> Stamp {
    use fluidcraft::parts::PartSource;
    let of_parts = c.tunnel.parts.iter().filter_map(|p| match &p.source {
        PartSource::Parametric { design: file, .. } | PartSource::Discrete { file, .. } | PartSource::Buildings { file, .. } => Some(file.as_path()),
        PartSource::Box { .. } | PartSource::Sphere { .. } | PartSource::Cylinder { .. } => None,
    });
    let mut files: Vec<&Path> = vec![];
    for f in std::iter::once(c.tunnel.stl.as_path()).chain(of_parts).filter(|f| !f.as_os_str().is_empty()) {
        if !files.contains(&f) {
            files.push(f);
        }
    }
    let read: Vec<Vec<u8>> = files.iter().filter_map(|f| std::fs::read(f).ok()).collect();
    let mut stamp = Stamp::new(env!("CARGO_PKG_VERSION"), &c.to_toml().unwrap_or_default(), &read);
    stamp.case_file = case_path.map(page_path);
    stamp.part_files = files.into_iter().map(page_path).collect();
    stamp
}

/// The case of the file `path` as people call it: "chip" for "chip.fluidcraft.toml".
pub(crate) fn case_name(path: &Path) -> Option<String> {
    let name = path.file_name()?.to_string_lossy();
    Some(name.strip_suffix(".toml").map(|n| n.strip_suffix(".fluidcraft").unwrap_or(n)).unwrap_or(&name).to_string())
}

/// A path as the page shows it: the user's home folder is "~", as in a bug report. A report goes
/// to others, and the name of that folder is the user's.
fn page_path(p: &Path) -> String {
    let homes = ["HOME", "USERPROFILE"].iter().filter_map(std::env::var_os).map(std::path::PathBuf::from).filter(|h| h.is_absolute() && h.parent().is_some());
    let under = homes.filter_map(|h| p.strip_prefix(h).ok()).next();
    under.map_or_else(|| p.display().to_string(), |rest| Path::new("~").join(rest).display().to_string())
}

/// Why the run ended, with what each stopping criterion it names asks for: "Steps: 300 iterations"
/// for a criterion called "Steps".
fn ended_by(c: &Case, why: &str, nb: bool) -> String {
    let kind = c.solver.method.run_kind();
    let asks = |name: &str| c.stopping.by_name(name).map(|x| format!("{name}: {}", crate::described::stops(&x.kind, kind, nb))).filter(|s| *s != format!("{name}: {name}"));
    // (criteria that end a run together are joined with " and ", which a name may hold too)
    let met = asks(why).or_else(|| why.split(" and ").map(asks).collect::<Option<Vec<_>>>().map(|v| v.join("; ")));
    met.unwrap_or_else(|| if nb { crate::described::ended(why) } else { why.into() })
}

/// What a run went on. Why it did not take a graphics card is for whoever runs it, who is told in Studio.
fn ran_on(device: &str) -> String {
    device.split(" (GPU not used").next().unwrap_or_default().into()
}

/// What runs on other meshes say of how far a run's values hang on its mesh.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Studied {
    /// Nothing: there are none.
    No,
    /// Two meshes give a first idea.
    Roughly,
    /// Three meshes, and a finer one could still move the main value too far, or nobody knows how far.
    Open,
    /// Three meshes give the numerical uncertainty.
    Yes,
}

impl Studied {
    /// `estimates`: the main value's first.
    fn by(estimates: &[Estimate]) -> Studied {
        match estimates.first() {
            None => Studied::No,
            Some(e) if e.convergence == Convergence::TwoGrids => Studied::Roughly,
            Some(e) if e.light == Light::Red => Studied::Open,
            Some(_) => Studied::Yes,
        }
    }
}

/// How far to trust the values of a run, `results`, and what the page says of it at its top.
fn trust(c: &Case, run: &RunInfo, wrong: Option<&EnergySpot>, results: &[&Goal], studied: Studied, nb: bool) -> (Fidelity, Vec<String>) {
    let words = |en: &str, no: &str| if nb { no.to_string() } else { en.to_string() };
    let ran = matches!(run.state.as_str(), "finished" | "stopped" | "failed" | "running");
    if !ran {
        return (Fidelity::Preview, vec![words("The case has not been run: this is its set-up.", "Caset er ikke kjørt: dette er oppsettet.")]);
    }
    if run.state == "failed" {
        return (Fidelity::Preview, vec![words("The run failed: it has no result to trust.", "Kjøringen feilet: den har ikke noe resultat å stole på.")]);
    }
    if let Some(e) = wrong {
        let why = crate::report_table::wrong_in_words(e, nb);
        return (Fidelity::Preview, vec![if nb { format!("Resultatet kan ikke brukes: {why}.") } else { format!("The result cannot be used: {why}.") }]);
    }
    let moving: Vec<&str> = results.iter().filter(|g| g.stats.light != Light::Green).map(|g| g.name.as_str()).collect();
    let rough = if run.state == "running" {
        Some(words("the run is still going", "kjøringen pågår fortsatt"))
    } else if c.lattice_cells().is_some_and(|n| n < PREVIEW_CELLS) {
        Some(if nb { format!("færre enn {PREVIEW_CELLS} celler over parten") } else { format!("fewer than {PREVIEW_CELLS} cells across the part") })
    } else if level_of(c) == Some(Level::Draft) {
        Some(words("it ran at Draft, on a coarse mesh", "den ble kjørt som Draft, på et grovt mesh"))
    } else if results.is_empty() {
        Some(words("it gave no value to judge by", "den ga ingen verdi å bedømme den etter"))
    } else if !moving.is_empty() {
        Some(match &moving[..] {
            [one] if nb => format!("{one} har ikke satt seg"),
            [one] => format!("{one} has not settled"),
            [first @ .., last] if first.len() < 3 && nb => format!("{} og {last} har ikke satt seg", first.join(", ")),
            [first @ .., last] if first.len() < 3 => format!("{} and {last} have not settled", first.join(", ")),
            _ if nb => format!("{} av {} verdier har ikke satt seg", moving.len(), results.len()),
            _ => format!("{} of {} values have not settled", moving.len(), results.len()),
        })
    } else if run.state != "finished" {
        Some(words("the run was stopped before its end", "kjøringen ble stoppet før den var ferdig"))
    } else {
        None
    };
    let fidelity = match (rough.is_some(), studied) {
        (true, _) => Fidelity::Preview,
        (false, Studied::Yes) => Fidelity::Verified,
        _ => Fidelity::Draft,
    };
    let why = rough.unwrap_or_else(|| {
        let steady = c.solver.method.run_kind() == RunKind::Steady;
        let (en, no) = match studied {
            Studied::Yes => {
                return words(
                    "every value has settled, and runs on three meshes give the numerical uncertainty",
                    "alle verdier har satt seg, og kjøringer på tre mesh gir den numeriske usikkerheten",
                )
            }
            Studied::Open => ("three meshes leave the values too uncertain", "tre mesh lar verdiene være for usikre"),
            Studied::Roughly => ("only two meshes tell how far the values hang on them", "bare to mesh sier hvor mye verdiene avhenger av dem"),
            Studied::No if steady => ("no mesh study has been done", "det er ikke gjort noen meshstudie"),
            Studied::No => ("no mesh or time-step study has been done", "det er ikke gjort mesh- eller tidsstegstudie"),
        };
        let so_far = words("every value has settled and the mesh is not coarse", "alle verdier har satt seg, og meshet er ikke grovt");
        format!("{so_far}, {} {}", words("but", "men"), words(en, no))
    });
    let lang = if nb { Lang::Nb } else { Lang::En };
    let approval = match studied {
        Studied::Yes => {
            words("The numerical uncertainty is below. It says nothing of errors in the models.", "Den numeriske usikkerheten står under. Den sier ikke noe om feil i modellene.")
        }
        Studied::Open => {
            words("The numerical uncertainty below is too large: not a basis for approval.", "Den numeriske usikkerheten under er for stor: ikke grunnlag for godkjenning.")
        }
        Studied::Roughly => words(
            "The numerical uncertainty below is a first idea, from two meshes: not a basis for approval.",
            "Den numeriske usikkerheten under er et første anslag, fra to mesh: ikke grunnlag for godkjenning.",
        ),
        Studied::No => words("Single case without an uncertainty estimate: not a basis for approval.", "Enkelttilfelle uten usikkerhetsestimat: ikke grunnlag for godkjenning."),
    };
    (fidelity, vec![format!("{}: {why}.", fluidcraft_report::text::fidelity(lang, fidelity).0), approval])
}

/// How many orders of magnitude each residual fell over the run: from the largest of its first
/// five measurements to its last. Equations that never measured a positive number are left out.
pub fn residual_drops(rows: &[crate::run::ResidualRow]) -> Vec<(String, f64)> {
    let Some(last) = rows.last() else { return vec![] };
    last.values
        .iter()
        .enumerate()
        .filter_map(|(k, r)| {
            let first = rows.iter().take(5).filter_map(|x| x.off.get(k).copied()).filter(|v| v.is_finite() && *v > 0.0).fold(f64::NAN, f64::max);
            let end = last.off.get(k).copied().filter(|v| v.is_finite() && *v > 0.0)?;
            (first.is_finite() && first > 0.0).then(|| (r.field.clone(), (first / end).log10()))
        })
        .collect()
}

/// A size in bytes in words: "1.2 GB".
fn bytes_text(b: f64) -> String {
    const UNITS: [&str; 5] = ["B", "kB", "MB", "GB", "TB"];
    let mut v = b;
    let mut k = 0;
    while v >= 1000.0 && k < UNITS.len() - 1 {
        v /= 1000.0;
        k += 1;
    }
    format!("{} {}", num(v), UNITS[k])
}

/// The "Run" section of the report: the mesh (its cells and check), the numerics with who chose
/// each value, the iterations or time steps with the wall time (what the run's system reports
/// measured, else only what is known: never a made-up number), how the run ended, and how far
/// each residual fell.
pub fn run_details(c: &Case, r: &RunData, nb: bool) -> RunDetails {
    use fluidcraft::reports::SystemQuantity as Q;
    use fluidcraft_report::html::count;
    let row = |name: &str, value: String| RunRow { name: name.into(), value, yours: None };
    let not_measured = if nb { "ikke målt" } else { "not measured" };
    let steady = c.solver.method.run_kind() == RunKind::Steady;
    let steps = r.samples.last().map_or(0, |s| s.step);

    // what the system reports of the case measured through the run
    let system = |q: Q| -> Vec<f64> {
        let Some(ctx) = r.ctx else { return vec![] };
        let reports = c.reports_with_parameters();
        let series = fluidcraft::reports::Series::new(&reports, r.samples, &ctx);
        let of_q = reports.iter().enumerate().filter(|(_, rep)| matches!(&rep.kind, ReportKind::System { quantity } if *quantity == q));
        of_q.flat_map(|(i, _)| series.at(i).iter().copied().filter(|v| v.is_finite()).collect::<Vec<_>>()).collect()
    };

    // the mesh
    let mut mesh = vec![];
    let generated = c.active_mesh().filter(|_| !matches!(c.solver.method, SolverMethod::Lbm { .. })).and_then(|m| m.generated.as_ref().map(|g| (m, g)));
    if let Some((m, g)) = generated {
        mesh.push(row("Mesh", m.name.clone()));
        mesh.push(row(if nb { "Celler" } else { "Cells" }, count(g.cells)));
        let bad: Vec<String> = g.quality.iter().filter(|q| !q.ok).map(fluidcraft::case::MeshCheck::to_look_at).collect();
        let check = match (g.quality.is_empty(), bad.len()) {
            (true, _) => (if nb { "ikke kontrollert" } else { "not checked" }).to_string(),
            (false, 0) => (if nb { "alle kontroller er innenfor det løseren takler godt" } else { "every check is within what the solver handles well" }).to_string(),
            (false, 1) if nb && m.to_look_at().is_empty() => {
                format!("egnet til å kjøre på. Ved kanter og i de tynne lagene langs veggene er 1 kontroll utenfor grensen sin, som på nesten alle deler: {}", bad[0])
            }
            (false, n) if nb && m.to_look_at().is_empty() => {
                format!("egnet til å kjøre på. Ved kanter og i de tynne lagene langs veggene er {n} kontroller utenfor grensene sine, som på nesten alle deler: {}", bad.join("; "))
            }
            (false, _) if m.to_look_at().is_empty() => fluidcraft::case::MeshCheck::fit_to_run(&bad),
            (false, n) => {
                let head = if nb { format!("{n} kontroll{} å se på", if n == 1 { "" } else { "er" }) } else { format!("{n} check{} to look at", if n == 1 { "" } else { "s" }) };
                format!("{head}: {}", bad.join("; "))
            }
        };
        mesh.push(row(if nb { "Meshkontroll" } else { "Mesh check" }, check));
    } else if let Some(n) = system(Q::CellCount).into_iter().map(|v| v as usize).max().or_else(|| crate::fv::cells_of(r.summary)) {
        mesh.push(row(if nb { "Celler" } else { "Cells" }, count(n)));
    } else if let Some(cells) = c.lattice_cells() {
        mesh.push(row(if nb { "Celler over parten" } else { "Cells across the part" }, cells.to_string()));
    } else {
        mesh.push(row(if nb { "Celler" } else { "Cells" }, not_measured.into()));
    }

    // the numerics of a pressure-based finite-volume run, each automatic or yours
    let mut numerics = vec![];
    if c.numerics_refused().is_none() {
        for n in c.solver.numerics.rows(c.numerics_shape()).into_iter().filter(|n| n.used) {
            numerics.push(RunRow { name: n.label.into(), value: n.words(), yours: Some(!n.value.is_auto()) });
        }
        let th = c.solver.numerics.threads_row();
        numerics.push(RunRow { name: if nb { "CPU-tråder" } else { "CPU threads" }.into(), value: th.value.to_string(), yours: Some(!th.is_auto()) });
    }

    // timing and memory
    let counted = if steady {
        if nb {
            "Iterasjoner"
        } else {
            "Iterations"
        }
    } else if nb {
        "Tidssteg"
    } else {
        "Time steps"
    };
    let mut timing = vec![row(counted, count(steps))];
    let step_times = system(Q::StepTime);
    let total = (r.wall_s > 0.0).then_some(r.wall_s);
    timing.push(row(if nb { "Klokketid, totalt" } else { "Wall time, total" }, total.map_or_else(|| not_measured.into(), fluidcraft_report::html::duration)));
    let per = if !step_times.is_empty() {
        Some((step_times.iter().sum::<f64>() / step_times.len() as f64, if nb { "middel av trinntidsrapporten" } else { "mean of the step time report" }))
    } else {
        total.filter(|_| steps > 0).map(|t| (t / steps as f64, if nb { "total / antall" } else { "total / count" }))
    };
    let per_name = if steady { if nb { "Klokketid per iterasjon" } else { "Wall time per iteration" } } else if nb { "Klokketid per tidssteg" } else { "Wall time per time step" };
    timing.push(row(per_name, per.map_or_else(|| not_measured.into(), |(v, how)| format!("{} ({how})", fluidcraft_report::html::duration(v)))));
    let peak = system(Q::Memory).into_iter().fold(f64::NAN, f64::max);
    timing.push(row(if nb { "Største minnebruk" } else { "Peak memory" }, if peak.is_finite() { bytes_text(peak) } else { not_measured.into() }));

    // how it ended
    let ended = match (r.state.as_str(), r.reason.as_deref()) {
        ("finished", Some(why)) => if nb { format!("stoppkriterium: {why}") } else { format!("stopping criterion: {why}") },
        ("finished", None) => (if nb { "ferdig" } else { "finished" }).into(),
        ("stopped", Some(why)) if why.contains("stopped by the user") => (if nb { "stoppet for hånd" } else { "stopped by hand" }).into(),
        ("stopped", Some(why)) => if nb { format!("stoppet: {why}") } else { format!("stopped: {why}") },
        ("stopped", None) => (if nb { "stoppet for hånd" } else { "stopped by hand" }).into(),
        ("failed", Some(why)) => if nb { format!("divergerte eller feilet: {why}") } else { format!("diverged or failed: {why}") },
        ("failed", None) => (if nb { "divergerte eller feilet" } else { "diverged or failed" }).into(),
        ("running", _) => (if nb { "kjøringen pågår" } else { "still running" }).into(),
        (other, _) => other.into(),
    };

    let drops = residual_drops(r.residuals);
    let residuals: Vec<RunRow> = drops
        .iter()
        .map(|(name, orders)| RunRow { name: name.clone(), value: format!("{orders:.1} {}", if nb { "størrelsesordener" } else { "orders of magnitude" }), yours: None })
        .collect();
    let mut groups = vec![
        RunGroup { title: "Mesh".into(), rows: mesh },
        RunGroup { title: if nb { "Numerikk" } else { "Numerics" }.into(), rows: numerics },
        RunGroup { title: if nb { "Tid og minne" } else { "Time and memory" }.into(), rows: timing },
        RunGroup { title: if nb { "Slutten av kjøringen" } else { "How the run ended" }.into(), rows: vec![row(if nb { "Avsluttet av" } else { "Ended by" }, ended)] },
    ];
    groups.push(RunGroup { title: if nb { "Residualer: hvor mye de falt" } else { "Residuals: how far they fell" }.into(), rows: residuals });
    RunDetails { groups }
}

/// The finding for a run whose parts were read from files that hold other shapes now.
fn parts_changed_finding(nb: bool) -> Finding {
    let (message, fix) = match nb {
        false => (
            "The parts have been changed since this run: its values and pictures are of the parts as they were then.",
            "Run the case again for the parts as they are now, or put back the files the run had.",
        ),
        true => (
            "Delene er endret etter denne kjøringen: verdiene og bildene er av delene slik de var da.",
            "Kjør caset på nytt for delene slik de er nå, eller legg tilbake filene kjøringen hadde.",
        ),
    };
    Finding { severity: Severity::Warning, message: message.into(), fix: Some(fix.into()) }
}

/// The finding for a run that ended with more energy in its flow at `e` than it can have.
fn wrong_finding(e: &EnergySpot, nb: bool) -> Finding {
    let why = crate::report_table::wrong_in_words(e, nb);
    let why = why[..1].to_uppercase() + &why[1..];
    let [x, y, z] = e.at.map(|v| preferred(v, "m"));
    let speed = preferred(e.speed, "m/s");
    let (message, fix) = match (e.cells, nb) {
        (0, false) => (
            format!("{why}. No steady flow gains energy on its way."),
            "Do not use the values of this run. Give the mesh one size of cells across the flow: the same Base size and Surface size, or both left to FluidCraft.",
        ),
        (0, true) => (
            format!("{why}. Ingen stasjonær strøm får mer energi på veien."),
            "Ikke bruk verdiene fra denne kjøringen. Gi nettet én cellestørrelse på tvers av strømmen: samme Base size og Surface size, eller la FluidCraft velge begge.",
        ),
        (_, false) => (
            format!("{why}. No steady flow gains energy on its way. It is worst at x = {x}, y = {y}, z = {z}, where the flow moves at {speed}."),
            "Do not use the values of this run. Run at a finer fidelity, or make the cells finer in that place.",
        ),
        (_, true) => (
            format!("{why}. Ingen stasjonær strøm får mer energi på veien. Verst er det ved x = {x}, y = {y}, z = {z}, der strømmen går i {speed}."),
            "Ikke bruk verdiene fra denne kjøringen. Kjør med en finere fidelity, eller gjør cellene finere på det stedet.",
        ),
    };
    Finding { severity: Severity::Error, message, fix: Some(fix.into()) }
}

/// The finding for a gas flow too fast for a constant density (Mach 0.3 and up): the lattice
/// Boltzmann and pressure-based solvers keep the density constant, so the result leaves out the
/// density changes (a first look) and, from about Mach 0.7, the shock waves (not the real flow).
/// The pressure-based solver with an ideal gas lets the gas compress: its finding is the shock
/// waves from Mach 0.7. The density-based solver lets the gas compress too, but it is inviscid,
/// laminar or k-ω SST with a wall-resolved mesh: that is its finding.
fn mach_finding(c: &Case, nb: bool) -> Option<Finding> {
    use fluidcraft_case::regime::{gas_mach, INCOMPRESSIBLE_BELOW_MACH, SHOCKS_FROM_MACH};
    if matches!(c.solver.method, SolverMethod::FvDensity { .. }) {
        let region = c.setup.regions.get(0);
        let flow = region.and_then(|r| c.setup.physics.by_name(&r.physics)).map(|p| p.turbulence);
        let laminar = flow == Some(fluidcraft_case::setup::Turbulence::Laminar);
        let (message, fix) = if flow == Some(fluidcraft_case::setup::Turbulence::KOmegaSst) && nb {
            (
                "Kjøringen er turbulent (k-ω SST, løst helt ned til veggen): grensesjiktene er turbulente fra forkanten av, for modellen har ingen overgang fra laminært, og nettet må løse dem med første celle ved y+ omtrent 1. Ellers blir friksjonen og varmefluksen feil.",
                "Les friksjonen og varmefluksen bare der veggens y+ er under 2. Ellers gjør du første prismelag tynnere.",
            )
        } else if flow == Some(fluidcraft_case::setup::Turbulence::KOmegaSst) {
            (
                "This run is turbulent (k-ω SST, resolved down to the wall): its boundary layers are turbulent from the leading edge, because the model has no laminar-to-turbulent transition, and the mesh must resolve them with the first cell at y+ of about 1. Otherwise friction and wall heat flux come out wrong.",
                "Read the friction and the wall heat flux only where the wall y+ is below 2. Otherwise make the first prism layer thinner.",
            )
        } else if laminar && nb {
            (
                "Kjøringen er laminær: grensesjiktene holder seg laminære langs hele legemet. Virkelige grensesjikt blir turbulente fra et Reynoldstall på omtrent 500 000 langs veggen (tidligere på ru eller forstyrrede flater), og har da flere ganger så stor friksjon og varmefluks.",
                "Bruk friksjonen og varmefluksen der grensesjiktet er laminært: nær nesa og forkantene, på små eller langsomme legemer og i tynn gass.",
            )
        } else if laminar {
            (
                "This run is laminar: its boundary layers stay laminar along the whole body. Real boundary layers turn turbulent from a Reynolds number of about 500 000 along the wall (sooner on rough or disturbed surfaces), and then have several times the friction and heat flux.",
                "Use the friction and the wall heat flux where the boundary layer is laminar: near the nose and the leading edges, on small or slow bodies and in thin gas.",
            )
        } else if nb {
            (
                "Kjøringen er friksjonsfri (inviskøs): den har ingen grensesjikt, så kreftene mangler friksjonsmotstanden, og temperaturen ved veggene stemmer bare der strømningen stopper opp (stagnasjonspunktene). Ellers blir en isolert vegg varmere enn gassen som strømmer forbi.",
                "Les kreftene som trykkrefter alene.",
            )
        } else {
            (
                "This run is inviscid: it has no boundary layers, so its forces leave out friction drag, and temperatures at walls are right only where the flow stops (stagnation points). Elsewhere an insulated wall gets hotter than the gas flowing past it.",
                "Read the forces as pressure forces alone.",
            )
        };
        return Some(Finding { severity: Severity::Info, message: message.into(), fix: Some(fix.into()) });
    }
    // the pressure-based solver with an ideal gas lets the gas compress; what it leaves out is the shock waves
    if let Some(g) = crate::advice::gas(c) {
        let m = g.mach.filter(|m| *m >= SHOCKS_FROM_MACH)?;
        let (message, fix) = if nb {
            (
                format!(
                    "Strømningen har Mach {}. Den trykkbaserte løseren lar gassen komprimere (ideell gass, med varmen fra trykkarbeid og friksjon), men den fanger ikke sjokkbølger: fra omtrent Mach {} kan et legeme få en lomme med overlydsstrømning og sjokkbølger, som denne løseren smører ut eller ikke får til å konvergere.",
                    format!("{m:.2}").replace('.', ","),
                    format!("{SHOCKS_FROM_MACH}").replace('.', ",")
                ),
                "Resultatet er ikke den virkelige strømningen ved denne farten: ikke bruk krefter og trykk fra denne kjøringen. Den tetthetsbaserte løseren får med sjokkbølgene. Under Mach 0,7 holder gassen i denne løseren.",
            )
        } else {
            (
                format!("The flow is at Mach {m:.2}. The pressure-based solver lets the gas compress (ideal gas, with the heat of the pressure work and of friction), but it has no shock capturing: from about Mach {SHOCKS_FROM_MACH} a body can get a pocket of supersonic flow with shock waves, which this solver smears or cannot settle."),
                "The result is not the real flow at this speed: do not use forces or pressures from this run. The density-based solver captures the shock waves. Below Mach 0.7 the gas of this solver holds.",
            )
        };
        return Some(Finding { severity: Severity::Warning, message, fix: Some(fix.into()) });
    }
    let s = crate::advice::stream(c)?;
    let m = gas_mach(s.speed, s.density).filter(|m| *m >= INCOMPRESSIBLE_BELOW_MACH)?;
    let air = s.fluid.eq_ignore_ascii_case("air");
    let (speed, pct) = (format!("{:.0}", In(s.speed.abs(), "m/s")), format!("{:.0}", 50.0 * m * m));
    let (message, fix) = if nb {
        let mach = format!("{m:.2}").replace('.', ",");
        let gas = if air { "i luft ved 15 °C".to_string() } else { format!("i «{}», regnet som luft ved 15 °C", s.fluid) };
        let what = if m < SHOCKS_FROM_MACH { format!("tetthetsendringer på omtrent {pct} %") } else { "tetthetsendringene og sjokkbølgene i en så rask strømning".to_string() };
        (
            format!("Strømningen har Mach {mach} ({speed} {gas}). Denne løseren holder tettheten konstant, så resultatet tar ikke med {what}."),
            if m < SHOCKS_FROM_MACH {
                "Les krefter og trykk som et første anslag. Under Mach 0,3 (omtrent 100 m/s i luft) holder det inkompressible resultatet."
            } else {
                "Resultatet er ikke den virkelige strømningen ved denne farten: ikke bruk krefter og trykk fra denne kjøringen. Den tetthetsbaserte løseren får med sjokkbølgene. Under Mach 0,3 (omtrent 100 m/s i luft) holder det inkompressible resultatet."
            },
        )
    } else {
        let gas = if air { "in air at 15 °C".to_string() } else { format!("in \u{201c}{}\u{201d}, taken as air at 15 °C", s.fluid) };
        let what = if m < SHOCKS_FROM_MACH { format!("density changes of about {pct} %") } else { "the density changes and the shock waves of a flow this fast".to_string() };
        (
            format!("The flow is at Mach {m:.2} ({speed} {gas}). This solver keeps the density constant, so this result leaves out {what}."),
            if m < SHOCKS_FROM_MACH {
                "Read forces and pressures as a first look. Below Mach 0.3 (about 100 m/s in air) the incompressible result holds."
            } else {
                "The result is not the real flow at this speed: do not use forces or pressures from this run. The density-based solver captures the shock waves. Below Mach 0.3 (about 100 m/s in air) the incompressible result holds."
            },
        )
    };
    Some(Finding { severity: Severity::Warning, message, fix: Some(fix.into()) })
}

/// The pressures on the case's hull panels, from what the run recorded (`panels.csv`): every
/// panel's peak, its time, the 10–90 % rise time before it and the wetted area then, worst
/// first (at most [`PANEL_ROWS`]), with what the reader should know: why there are none (when
/// the case has panels), how a panel's pressure is taken, and a worst peak that the mesh or the
/// time steps do not resolve.
fn panel_section(c: &Case, run: &RunData, nb: bool) -> (Option<PanelSection>, Vec<Finding>) {
    let Some(set) = c.setup.panels.iter().next() else {
        return (None, vec![]);
    };
    let finding = |severity, en: String, no: String| Finding { severity, message: if nb { no } else { en }, fix: None };
    let recorded = run.panels.filter(|r| !r.panels.is_empty() && !r.times.is_empty());
    let Some(rec) = recorded.filter(|_| run.state != "failed") else {
        let (en, no) = if run.state == "failed" && recorded.is_some() {
            ("the run failed, and the pressures that led up to the failure are not to be trusted", "kjøringen feilet, og trykkene fram mot feilen er ikke til å stole på")
        } else if run.state == "failed" {
            ("the run failed before it recorded any", "kjøringen feilet før den registrerte noen")
        } else if run.state == "running" {
            ("they come from the pressures the run records, once it has ended", "de kommer fra trykkene kjøringen registrerer, når den er ferdig")
        } else {
            (
                "the run recorded none (a free-surface finite-volume run records them in its run folder when its mesh has the panels' surfaces)",
                "kjøringen registrerte ingen (en finite-volum-kjøring med fri overflate lagrer dem i kjøringsmappen når meshet har panelenes flater)",
            )
        };
        let f = finding(Severity::Info, format!("No hull panel pressures for \"{}\": {en}.", set.name), format!("Ingen paneltrykk for «{}»: {no}.", set.name));
        return (None, vec![f]);
    };
    let n = rec.panels.len();
    let panels: Vec<Panel> = rec.panels.iter().map(|p| Panel { name: p.name.clone(), min: p.min.into(), max: p.max.into() }).collect();
    // the wetted area stands in for the faces' area: the area at the peak is the wetted one
    let history = PanelHistory { panels, times: rec.times.clone(), pressures: rec.pressure.clone(), areas: rec.wetted.clone() };
    let mut summary = history.summary();
    // a panel that never got wet has no peak to speak of (its pressure is the air's)
    let wet: Vec<bool> = (0..n).map(|j| rec.wetted.iter().any(|r| r.get(j).is_some_and(|a| *a > 0.0))).collect();
    for (s, _) in summary.iter_mut().zip(&wet).filter(|(_, w)| !**w) {
        (s.peak, s.t_peak, s.rise_time, s.area_at_peak) = (f64::NAN, f64::NAN, None, 0.0);
    }
    let wet_count = wet.iter().filter(|w| **w).count();
    let mut section = PanelSection::new(&summary);
    let (t0, t1, k) = (rec.times[0], rec.times[rec.times.len() - 1], rec.times.len());
    let sizes: Vec<f64> = c.setup.panels.iter().map(|p| p.size.value).collect();
    let size = sizes.iter().all(|s| *s == sizes[0]).then_some(sizes[0]);
    section.notes.push(match (nb, size) {
        (false, Some(s)) => format!(
            "From the pressures the run recorded on {n} panels of about {s}, t = {} to {} s ({k} time steps); {wet_count} of them got wet.",
            num(t0),
            num(t1),
            s = In(s, "m")
        ),
        (false, None) => format!("From the pressures the run recorded on {n} panels, t = {} to {} s ({k} time steps); {wet_count} of them got wet.", num(t0), num(t1)),
        (true, Some(s)) => format!(
            "Fra trykkene kjøringen registrerte på {n} paneler på omtrent {s}, t = {} til {} s ({k} tidssteg); {wet_count} av dem ble våte.",
            num(t0),
            num(t1),
            s = In(s, "m")
        ),
        (true, None) => format!("Fra trykkene kjøringen registrerte på {n} paneler, t = {} til {} s ({k} tidssteg); {wet_count} av dem ble våte.", num(t0), num(t1)),
    });
    section.notes.push(if nb {
        "Et panels trykk er det arealvektede snittet over meshflatene med senter i boksen (i legemets egne koordinater), tørre flater medregnet, som overtrykk med null ved domenets åpne topp; den våte flaten er flatene der cellen er minst halvt full av vann.".into()
    } else {
        "A panel's pressure is the area-weighted mean over the mesh faces whose centres fall in its box (in the body's own coordinates), dry faces included, as gauge pressure with zero at the domain's open top; its wetted area is that of its faces whose cells are at least half water.".into()
    });
    if n > PANEL_ROWS {
        section.notes.push(if nb {
            format!("Tabellen viser de {PANEL_ROWS} av {n} panelene med høyest topp; panels.csv i kjøringsmappen har alle.")
        } else {
            format!("The table lists the {PANEL_ROWS} of {n} panels with the highest peaks; panels.csv in the run folder has them all.")
        });
    }
    let mut findings = vec![];
    if wet_count == 0 {
        findings.push(finding(
            Severity::Info,
            format!("None of the {n} hull panels got wet in the recorded time (t = {} to {} s).", num(t0), num(t1)),
            format!("Ingen av de {n} panelene på skroget ble våte i den registrerte tiden (t = {} til {} s).", num(t0), num(t1)),
        ));
    }
    // a run starts at t = 0 and records after every step, so the first line is one step in;
    // later, or with a stretch missing, the record leaves pressures out (a run continued
    // without the earlier run's panel pressures)
    if k > 1 {
        let first_step = rec.times[1] - rec.times[0];
        if t0 > 3.0 * first_step {
            findings.push(finding(
                Severity::Warning,
                format!("The recorded panel pressures start at t = {} s, not at the start of the run: the peaks leave out the pressures before it.", num(t0)),
                format!("De registrerte paneltrykkene starter ved t = {} s, ikke ved starten av kjøringen: toppene utelater trykkene før det.", num(t0)),
            ));
        }
        // a gap: a step five times the one before it (time steps change more gently)
        let gap = rec.times.windows(3).map(|w| (w[1], w[2], w[2] - w[1], w[1] - w[0])).find(|(_, _, dt, before)| *dt > 5.0 * before);
        if let Some((a, b, _, _)) = gap {
            findings.push(finding(
                Severity::Warning,
                format!("The recorded panel pressures miss t = {} to {} s: the peaks leave out the pressures then.", num(a), num(b)),
                format!("De registrerte paneltrykkene mangler t = {} til {} s: toppene utelater trykkene da.", num(a), num(b)),
            ));
        }
    }
    // the worst panel: enough faces to average over, and a rise the time steps follow
    if let Some(w) = section.rows.first().filter(|w| w.peak.is_finite()) {
        if let Some(p) = rec.panels.iter().find(|p| p.name == w.name).filter(|p| p.faces < 4) {
            findings.push(Finding {
                severity: Severity::Warning,
                message: if nb {
                    format!("Det verste panelet, {}, har bare {} meshflater: trykket er et snitt over for få flater til å si hvordan det fordeler seg over panelet.", w.name, p.faces)
                } else {
                    format!("The worst panel, {}, holds only {} mesh faces: its pressure is an average over too few faces to show how it spreads over the panel.", w.name, p.faces)
                },
                fix: Some(if nb { "Bruk et finere mesh på skroget, eller større paneler.".into() } else { "Use a finer mesh on the hull, or bigger panels.".into() }),
            });
        }
        let ip = rec.times.iter().position(|t| *t == w.t_peak).unwrap_or(0);
        let step = if ip > 0 { rec.times[ip] - rec.times[ip - 1] } else { rec.times.get(1).map_or(0.0, |t| t - rec.times[0]) };
        if let Some(rise) = w.rise_time.filter(|r| step > 0.0 && *r < 3.0 * step) {
            findings.push(Finding {
                severity: Severity::Warning,
                message: if nb {
                    format!(
                        "Trykket på det verste panelet, {}, stiger fra 10 til 90 % på {} ms, med tidssteg på {} ms: tidsstegene følger ikke toppen, og mindre tidssteg kan endre den.",
                        w.name,
                        num(rise * 1e3),
                        num(step * 1e3)
                    )
                } else {
                    format!(
                        "The pressure on the worst panel, {}, rises from 10 to 90 % in {} ms, with time steps of {} ms: the time steps do not follow the peak, and smaller ones may change it.",
                        w.name,
                        num(rise * 1e3),
                        num(step * 1e3)
                    )
                },
                fix: Some(if nb {
                    format!("Bruk tidssteg på {} ms eller mindre rundt nedslaget (et lavere Courant-tall).", num(rise / 3.0 * 1e3))
                } else {
                    format!("Use time steps of {} ms or less around the impact (a lower Courant number).", num(rise / 3.0 * 1e3))
                }),
            });
        }
    }
    section.rows.truncate(PANEL_ROWS);
    (Some(section), findings)
}

/// What the resolution check needs from a lattice case: inlet speed, body size, viscosity and
/// cell size. None without a part or for a non-lattice solver (whose cell size varies; that
/// comes with the solver's own fields).
pub fn resolution_inputs(case: &Case, part_size: Option<[f64; 3]>) -> Option<fluidcraft_report::resolution::Inputs> {
    if !matches!(case.solver.method, SolverMethod::Lbm { .. }) {
        return None;
    }
    let o = case.tunnel_opts();
    let size = part_size?.map(|x| x * o.scale);
    let l = size[1].max(size[2]);
    let (_, dx) = layout(size, o.cells, o.domain.as_ref(), o.faces.as_ref());
    (l > 0.0).then_some(fluidcraft_report::resolution::Inputs { speed: o.speed, length: l, nu: o.nu, dx, integral: None, dissipation: None, wall_model: false })
}

/// The resolution check, measured where the solver's fields are at hand: the cell size near the
/// body becomes the finest level's (`wall_dx`), and Δx/η is given per level and over all cells.
pub fn resolution(case: &Case, part_size: Option<[f64; 3]>, fields: Option<&fluidcraft::refine::ResolutionFields>, nb: bool) -> Option<fluidcraft_report::resolution::Resolution> {
    let mut i = resolution_inputs(case, part_size)?;
    resolution_with(&mut i, case, fields, nb)
}

/// [`resolution`] with prepared inputs (overrides already applied).
pub fn resolution_with(
    i: &mut fluidcraft_report::resolution::Inputs,
    case: &Case,
    fields: Option<&fluidcraft::refine::ResolutionFields>,
    nb: bool,
) -> Option<fluidcraft_report::resolution::Resolution> {
    let f = fields.filter(|f| !f.dx.is_empty());
    if let Some(f) = f.filter(|f| f.wall_dx.is_finite() && f.wall_dx > 0.0) {
        i.dx = f.wall_dx;
    }
    let mut r = fluidcraft_report::resolution::assess(i, nb);
    r.field = f.and_then(|f| fluidcraft_report::resolution::field_view(&f.dx, &f.eps, &f.level, case.tunnel_opts().nu, nb));
    Some(r)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synthetic() -> Vec<Sample> {
        (0..800).map(|k| Sample { step: k * 10, time: k as f64 * 0.01, force: [2.0 + 0.05 * (k as f64 * 0.3).sin(), 0.0, 0.1], moment: [0.0; 3], cd: 0.0, probes: Default::default(), loads: Default::default(), courant: [f64::NAN; 2], surface_stats: vec![] }).collect()
    }

    #[test]
    fn report_of_a_synthetic_run() {
        let mut case = Case::default();
        case.tunnel.speed = 20.0;
        let samples = synthetic();
        let run = RunData {
            state: "finished".into(),
            reason: Some("3 flow-throughs".into()),
            samples: &samples,
            ctx: Some(ReportContext::new(1.2, 20.0, 0.01, 0.1)),
            wall_s: 42.0,
            device: "cpu".into(),
            stored: None,
            panels: None,
            residuals: &[],
            summary: "",
            energy_spot: None,
            other_parts: false,
            other_version: false,
        };
        let r = build(Inputs {
            case: &case,
            case_path: None,
            part_size: Some([0.3, 0.1, 0.1]),
            run: Some(run),
            figures: vec![],
            lang: Lang::En,
            title: None,
            hidden_plots: vec![],
            uncertainty: vec![],
        });
        assert_eq!(r.goals.len(), case.reports.len());
        let drag = r.goals.iter().find(|g| g.name == "Drag force").unwrap();
        assert!((drag.stats.mean.unwrap() - 2.0).abs() < 0.01, "{:?}", drag.stats);
        assert_eq!(drag.stats.light, Light::Green);
        // speed was changed by the user, nu is the default, the time step is auto
        let by = |n: &str| r.settings.iter().find(|s| s.name == n).unwrap().value.source.clone();
        assert_eq!(by("Inlet speed"), Source::User);
        assert!(source::is_default(&by("Kinematic viscosity")));
        assert!(matches!(by("Time step"), Source::Auto { .. }));
        // the default case has 32 cells: a preview, and the rule says why
        assert_eq!(r.fidelity, Fidelity::Preview);
        assert!(r.notices[0].contains("cells across the part"));
        let html = fluidcraft_report::html::render(&r);
        assert!(html.contains("Drag coefficient monitor") && html.contains("<svg") && html.contains("auto"));
        let nb = build(Inputs {
            case: &case,
            case_path: None,
            part_size: Some([0.3, 0.1, 0.1]),
            run: None,
            figures: vec![],
            lang: Lang::Nb,
            title: None,
            hidden_plots: vec![],
            uncertainty: vec![],
        });
        assert!(fluidcraft_report::html::render(&nb).contains("Innstillinger og hvor de kommer fra"));
    }

    /// The report says where the walls of a lattice run get their friction, and who chose it.
    #[test]
    fn the_report_says_whether_the_walls_of_a_lattice_take_the_law_of_the_wall() {
        use fluidcraft_case::setup::WallTreatment;
        let mut case = Case::default();
        let friction = |case: &Case, nb: bool| {
            let name = if nb { "Friksjon på vegger" } else { "Friction of the walls" };
            settings(case, Some([3.0, 1.0, 1.0]), nb).into_iter().find(|s| s.name == name).map(|s| (s.value.value, s.value.source))
        };
        // a part one metre across in air: a Reynolds number of 1.3 million at 20 m/s, and of a tenth of that at 2 m/s
        case.tunnel.speed = 20.0;
        let (said, by) = friction(&case, false).unwrap();
        assert!(said == "law of the wall" && matches!(by, Source::Auto { .. }), "{said}, {by:?}");
        assert_eq!(friction(&case, true).unwrap().0, "veggloven");
        case.tunnel.speed = 2.0;
        assert_eq!(friction(&case, false).unwrap().0, "from the cells (the wall holds the fluid)");
        case.setup.physics.0[0].wall_treatment = WallTreatment::WallFunctions;
        assert_eq!(friction(&case, false), Some(("law of the wall".to_string(), Source::User)));
        // where the cells see all of the flow, there is nothing to choose
        case.tunnel.speed = 2e-4;
        assert_eq!(friction(&case, false), None);
    }

    #[test]
    fn the_pressure_based_gas_is_a_finding_only_where_shock_waves_can_form() {
        let mut case = Case::default();
        case.solver.method = SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        let all = |case: &Case, lang| {
            build(Inputs { case, case_path: None, part_size: Some([0.3, 0.1, 0.1]), run: None, figures: vec![], lang, title: None, hidden_plots: vec![], uncertainty: vec![] })
                .findings
        };
        let mach = |case: &Case, lang| all(case, lang).into_iter().find(|f| f.message.contains("Mach"));
        // with a constant density, 150 m/s (Mach 0.44) leaves the density changes out
        case.tunnel.speed = 150.0;
        assert!(mach(&case, Lang::En).unwrap().message.contains("keeps the density constant"));
        // with the gas on, the same speed is nothing to report, and the density is not called constant
        // (as the command does: a physics the user touched is not rebuilt from the tunnel's inputs)
        let edit = serde_json::from_value(serde_json::json!({"command": "physics.set", "name": "Fluid", "equation_of_state": {"type": "ideal_gas"}})).unwrap();
        case.setup.apply(edit).unwrap();
        assert!(!case.setup.physics.0[0].equation_of_state.is_constant_density());
        assert!(mach(&case, Lang::En).is_none(), "{:?}", mach(&case, Lang::En));
        // Mach 0.8 (272 m/s at 15 °C): shock waves can form and the solver does not capture them
        case.tunnel.speed = 272.0;
        let f = mach(&case, Lang::En).expect("Mach 0.8");
        assert!(f.message.contains("Mach 0.80") && f.message.contains("no shock capturing") && !f.message.contains("density constant"), "{}", f.message);
        assert!(matches!(f.severity, Severity::Warning) && f.fix.as_deref().unwrap().contains("do not use forces or pressures from this run"), "{f:?}");
        let f = mach(&case, Lang::Nb).unwrap();
        assert!(f.message.contains("Mach 0,80") && f.message.contains("fanger ikke sjokkbølger") && f.message.contains("Mach 0,7 "), "{}", f.message);
        assert!(f.fix.as_deref().unwrap().contains("ikke bruk krefter og trykk"), "{:?}", f.fix);
    }

    #[test]
    fn a_flow_too_fast_for_a_constant_density_is_a_finding() {
        let mut case = Case::default();
        let mach = |case: &Case, lang| {
            build(Inputs { case, case_path: None, part_size: Some([0.3, 0.1, 0.1]), run: None, figures: vec![], lang, title: None, hidden_plots: vec![], uncertainty: vec![] })
                .findings
                .into_iter()
                .find(|f| f.message.contains("Mach"))
        };
        assert!(mach(&case, Lang::En).is_none(), "10 m/s");
        case.tunnel.speed = 400.0;
        let f = mach(&case, Lang::En).expect("400 m/s is Mach 1.18");
        assert!(f.message.contains("Mach 1.18 (400 m/s in air at 15 °C)") && f.message.contains("shock waves"), "{}", f.message);
        assert!(matches!(f.severity, Severity::Warning) && f.fix.is_some());
        assert!(f.fix.as_deref().unwrap().contains("do not use forces or pressures from this run"), "{:?}", f.fix);
        let f = mach(&case, Lang::Nb).unwrap();
        assert!(f.message.contains("Mach 1,18") && f.message.contains("sjokkbølgene"), "{}", f.message);
        assert!(f.fix.as_deref().unwrap().contains("ikke bruk krefter og trykk"), "{:?}", f.fix);
        case.tunnel.speed = 150.0;
        let f = mach(&case, Lang::En).unwrap();
        assert!(f.message.contains("density changes of about 10 %"), "{}", f.message);
        assert!(f.fix.as_deref().unwrap().starts_with("Read forces and pressures as a first look"), "{:?}", f.fix);
        let f = mach(&case, Lang::Nb).unwrap();
        assert!(f.fix.as_deref().unwrap().starts_with("Les krefter og trykk som et første anslag"), "{:?}", f.fix);
        // the density-based solver lets the gas compress: no Mach finding, but it is inviscid
        case.solver.method = SolverMethod::FvDensity { flux: Default::default(), time: Default::default() };
        let all = |case: &Case, lang| {
            build(Inputs { case, case_path: None, part_size: Some([0.3, 0.1, 0.1]), run: None, figures: vec![], lang, title: None, hidden_plots: vec![], uncertainty: vec![] })
                .findings
        };
        let en = all(&case, Lang::En);
        assert!(en.iter().all(|f| !f.message.contains("density constant")), "{en:?}");
        let f = en.iter().find(|f| f.message.starts_with("This run is inviscid")).expect("the inviscid finding");
        assert!(matches!(f.severity, Severity::Info) && f.fix.as_deref() == Some("Read the forces as pressure forces alone."), "{f:?}");
        assert!(all(&case, Lang::Nb).iter().any(|f| f.message.starts_with("Kjøringen er friksjonsfri")));
        // laminar: friction and heat flux are there, but only a laminar boundary layer's
        case.setup.physics.0[0].turbulence = fluidcraft_case::setup::Turbulence::Laminar;
        let en = all(&case, Lang::En);
        let f = en.iter().find(|f| f.message.starts_with("This run is laminar")).expect("the laminar finding");
        assert!(matches!(f.severity, Severity::Info) && f.fix.as_deref().unwrap().contains("wall heat flux"), "{f:?}");
        assert!(en.iter().all(|f| !f.message.starts_with("This run is inviscid")), "{en:?}");
        assert!(all(&case, Lang::Nb).iter().any(|f| f.message.starts_with("Kjøringen er laminær")));
    }

    /// Three panels recorded every `dt` up to 0.03 s: a 200 kPa half-sine slam of 4 ms from
    /// t = 0.01 s on the keel panel (of `keel_faces` faces), 10 kPa on a side panel once wet,
    /// and a deck panel that stays dry (in air at 50 Pa).
    fn slam(dt: f64, keel_faces: usize) -> PanelRecord {
        use fluidcraft_case::results::PanelLayout;
        let layout = |name: &str, faces: usize| PanelLayout { name: name.into(), min: [0.0; 3], max: [0.25; 3], faces, area: 0.0625 };
        let times: Vec<f64> = (1..).map(|k| k as f64 * dt).take_while(|t| *t <= 0.03 + 1e-12).collect();
        let keel = |t: f64| if (0.01..0.014).contains(&t) { 2e5 * (std::f64::consts::PI * (t - 0.01) / 0.004).sin() } else { 0.0 };
        let wet = |t: f64| t > 0.01;
        PanelRecord {
            panels: vec![layout("P01-01", keel_faces), layout("P01-02", 12), layout("P01-03", 12)],
            pressure: times.iter().map(|t| vec![keel(*t), if wet(*t) { 1e4 } else { 0.0 }, 50.0]).collect(),
            wetted: times.iter().map(|t| vec![if wet(*t) { 0.0625 } else { 0.0 }, if wet(*t) { 0.03 } else { 0.0 }, 0.0]).collect(),
            times,
        }
    }

    #[test]
    fn panel_pressures_come_from_the_record_worst_first() {
        use fluidcraft_case::setup::{Body, BodyMotion, Panels};
        let mut case = Case::default();
        case.setup.bodies.add(Body {
            name: "Boat".into(),
            surfaces: vec!["Hull/surface".into()],
            mass: 4000.0,
            cg: [0.0; 3],
            inertia: [2e3, 1e4, 1e4],
            motion: BodyMotion::Free { dofs: [true; 6] },
            initial_velocity: [0.0; 3],
            launch: None,
            mooring: Default::default(),
            provenance: Default::default(),
        });
        let run = |state: &str, panels: Option<&'static PanelRecord>| RunData {
            state: state.into(),
            reason: None,
            samples: &[],
            ctx: None,
            wall_s: 1.0,
            device: "cpu".into(),
            stored: None,
            panels,
            residuals: &[],
            summary: "",
            energy_spot: None,
            other_parts: false,
            other_version: false,
        };
        let says = |f: &[Finding], what: &str| f.iter().any(|f| f.message.contains(what));
        let fine: &'static PanelRecord = Box::leak(Box::new(slam(1e-4, 12)));
        // no panels in the case: nothing to say
        assert_eq!(panel_section(&case, &run("finished", Some(fine)), false), (None, vec![]));
        case.setup.panels.add(Panels { name: "Hull panels".into(), body: "Boat".into(), surfaces: vec!["Hull/surface".into()], size: Panels::auto_size(), provenance: Default::default() });

        let (section, findings) = panel_section(&case, &run("finished", Some(fine)), false);
        let section = section.expect("the case has panels and the run recorded them");
        assert_eq!(section.rows.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(), ["P01-01", "P01-02", "P01-03"], "worst first, the dry one last");
        let keel = &section.rows[0];
        assert!((keel.peak - 2e5).abs() < 1e-3 * 2e5 && (keel.t_peak - 0.012).abs() < 1e-9, "{keel:?}");
        // 10–90 % of a half sine: (asin 0.9 − asin 0.1) of its 4 ms over π
        let rise = 0.004 / std::f64::consts::PI * (0.9f64.asin() - 0.1f64.asin());
        assert!((keel.rise_time.unwrap() - rise).abs() < 2e-5, "{:?} vs {rise}", keel.rise_time);
        assert_eq!(keel.area_at_peak, 0.0625);
        assert!(section.rows[2].peak.is_nan() && section.rows[2].rise_time.is_none(), "never wet: {:?}", section.rows[2]);
        assert!(section.notes[0].contains("3 panels of about 0.25 m") && section.notes[0].contains("(300 time steps); 2 of them got wet"), "{:?}", section.notes);
        assert!(findings.is_empty(), "{findings:?}");
        let html = fluidcraft_report::html::render(&build(Inputs {
            case: &case,
            case_path: None,
            part_size: None,
            run: Some(run("finished", Some(fine))),
            figures: vec![],
            lang: Lang::En,
            title: None,
            hidden_plots: vec![],
            uncertainty: vec![],
        }));
        assert!(html.contains("id=\"panels\"") && html.contains("never wet") && html.contains("area-weighted mean"), "the section, its dry panel and its notes");

        // steps too coarse for the rise, and a worst panel of two faces
        let coarse: &'static PanelRecord = Box::leak(Box::new(slam(2e-3, 2)));
        let (section, findings) = panel_section(&case, &run("finished", Some(coarse)), false);
        assert!(section.is_some());
        assert!(says(&findings, "the time steps do not follow the peak") && says(&findings, "holds only 2 mesh faces"), "{findings:?}");

        // a record that starts late, or misses a stretch (a run continued without the earlier
        // pressures): the peaks may be in what is missing
        let mut late = slam(1e-4, 12);
        late.times.iter_mut().for_each(|t| *t += 0.5);
        let late: &'static PanelRecord = Box::leak(Box::new(late));
        let (_, findings) = panel_section(&case, &run("finished", Some(late)), false);
        assert!(says(&findings, "start at t = 0.5001 s"), "{findings:?}");
        let mut gap = slam(1e-4, 12);
        gap.times.drain(50..150);
        gap.pressure.drain(50..150);
        gap.wetted.drain(50..150);
        let gap: &'static PanelRecord = Box::leak(Box::new(gap));
        let (_, findings) = panel_section(&case, &run("finished", Some(gap)), false);
        let missed = format!("miss t = {} to {} s", num(gap.times[49]), num(gap.times[50]));
        assert!(says(&findings, &missed) && !says(&findings, "start at"), "{missed}: {findings:?}");

        // no section, and the reason, for a failed run, a running one and one without a record
        for (state, rec, why) in [
            ("failed", Some(fine), "the run failed, and the pressures"),
            ("failed", None, "the run failed before it recorded any"),
            ("running", None, "once it has ended"),
            ("finished", None, "recorded none"),
        ] {
            let (section, findings) = panel_section(&case, &run(state, rec), false);
            assert!(section.is_none(), "{state}");
            assert!(says(&findings, "No hull panel pressures for \"Hull panels\"") && says(&findings, why), "{state}: {findings:?}");
        }

        // many panels: the worst ones, and where the rest are
        let mut many = slam(1e-4, 12);
        many.panels = (0..PANEL_ROWS + 5).map(|j| fluidcraft_case::results::PanelLayout { name: format!("H{j:02}-01"), ..many.panels[0].clone() }).collect();
        for (p, w) in many.pressure.iter_mut().zip(&mut many.wetted) {
            *p = (0..PANEL_ROWS + 5).map(|j| p[0] * (1.0 + j as f64)).collect();
            *w = vec![w[0]; PANEL_ROWS + 5];
        }
        let many: &'static PanelRecord = Box::leak(Box::new(many));
        let (section, _) = panel_section(&case, &run("finished", Some(many)), false);
        let section = section.unwrap();
        assert_eq!(section.rows.len(), PANEL_ROWS);
        assert_eq!(section.rows[0].name, format!("H{:02}-01", PANEL_ROWS + 4));
        assert!(section.notes.iter().any(|n| n.contains("30 of 35 panels")), "{:?}", section.notes);
    }
}

#[cfg(test)]
mod run_section_tests {
    use super::*;
    use crate::run::ResidualRow;

    fn row(step: usize, v: f64) -> ResidualRow {
        let r = crate::run::Residual { field: "p".into(), value: v };
        ResidualRow { step, time: 0.0, values: vec![r], first: vec![v], off: vec![v], read: Default::default() }
    }

    #[test]
    fn residuals_fall_from_the_largest_of_the_first_five_to_the_last() {
        let rows: Vec<ResidualRow> = [1.0, 2.0, 1.5, 1.0, 1.0, 0.1, 0.02].iter().enumerate().map(|(i, v)| row(i + 1, *v)).collect();
        let d = residual_drops(&rows);
        assert_eq!(d.len(), 1);
        assert!((d[0].1 - 2.0).abs() < 1e-12, "{d:?}");
        assert!(residual_drops(&[]).is_empty());
        // a residual that is zero at the end has no finite drop
        assert!(residual_drops(&[row(1, 1.0), row(2, 0.0)]).is_empty());
    }

    #[test]
    fn a_run_that_was_stopped_or_diverged_says_so_and_nothing_is_invented() {
        let case = Case::default();
        let run = |state: &str, reason: Option<&str>| RunData {
            state: state.into(),
            reason: reason.map(String::from),
            samples: &[],
            ctx: None,
            wall_s: 0.0,
            device: "cpu".into(),
            stored: None,
            panels: None,
            residuals: &[],
            summary: "",
            energy_spot: None,
            other_parts: false,
            other_version: false,
        };
        let ended = |r: RunData| run_details(&case, &r, false).groups.iter().find(|g| g.title == "How the run ended").unwrap().rows[0].value.clone();
        assert_eq!(ended(run("stopped", Some("stopped by the user"))), "stopped by hand");
        assert_eq!(ended(run("failed", Some("the pressure diverged"))), "diverged or failed: the pressure diverged");
        assert_eq!(ended(run("finished", Some("Maximum steps reached"))), "stopping criterion: Maximum steps reached");
        let d = run_details(&case, &run("finished", None), false);
        let all: Vec<&str> = d.groups.iter().flat_map(|g| g.rows.iter()).map(|r| r.value.as_str()).collect();
        assert!(all.iter().filter(|v| **v == "not measured").count() >= 3, "{all:?}");
    }
}

/// The page a reader gets: what it says of a run, against what Studio says of the same one.
#[cfg(test)]
mod page_tests {
    use super::*;
    use crate::report_table::{in_words, rows, trend_words};
    use fluidcraft::case::{MeshKind, ObjectList, PolySource, Report as CaseReport, StopCriterion, StopKind};
    use fluidcraft::reports::{PressureKind, SampleStat, SurfaceStat, SystemQuantity, VolumeStat, Weighting};
    use fluidcraft_report::html::render;

    /// A wind tunnel run by the finite-volume solver, steady, at `level`.
    fn steady(level: Level) -> Case {
        let mut c = Case::starting(Default::default());
        assert_eq!(c.solver.method.run_kind(), RunKind::Steady, "a new case is steady");
        fluidcraft::preflight::set_level(&mut c, level).unwrap();
        c
    }

    /// `n` iterations with the force `f(k)` at each.
    fn iterations(n: usize, f: impl Fn(f64) -> [f64; 3]) -> Vec<Sample> {
        (1..=n).map(|k| Sample { step: k, time: k as f64, force: f(k as f64), ..crate::report_table::EMPTY }).collect()
    }

    fn run<'a>(state: &str, samples: &'a [Sample]) -> RunData<'a> {
        RunData {
            state: state.into(),
            reason: None,
            samples,
            // ½ ρ U² A = 10 N
            ctx: Some(ReportContext::new(2.0, 1.0, 10.0, 1.0)),
            wall_s: 42.0,
            device: "cpu".into(),
            stored: None,
            panels: None,
            residuals: &[],
            summary: "Pressure-based solver; 136590 cells; steady",
            energy_spot: None,
            other_parts: false,
            other_version: false,
        }
    }

    fn page(case: &Case, run: Option<RunData>, lang: Lang) -> (Report, String) {
        let r = build(Inputs { case, case_path: None, part_size: None, run, figures: vec![], lang, title: None, hidden_plots: vec![], uncertainty: vec![] });
        let html = render(&r);
        (r, html)
    }

    /// The drag settles, the lift still climbs, by little of the whole force, and the side force swings.
    fn three(k: f64) -> [f64; 3] {
        [11.39 * (1.0 + (-k / 20.0).exp()), 10.0 + 0.5 * (k * 0.9).sin(), 2.0 + 0.004 * k]
    }

    #[test]
    fn a_mesh_fit_to_run_on_is_told_so_in_both_languages() {
        use fluidcraft::case::{MeshCheck, MeshState};
        let check = |field: &str, label: &str, text: &str, limit: &str| MeshCheck {
            field: field.into(),
            label: label.into(),
            value: 1.0,
            text: text.into(),
            ok: false,
            limit: limit.into(),
        };
        let quality = vec![check("max_skewness", "Max skewness", "0.822", "at most 0.5")];
        let mut c = steady(Level::Standard);
        let i = c.meshes.iter().position(|m| m.name == c.solver.mesh).unwrap();
        c.meshes.0[i].generated = Some(MeshState {
            inputs_hash: "1".into(),
            inputs: Default::default(),
            cells: 180_555,
            faces: 600_000,
            points: 210_000,
            quality,
            warnings: vec![],
            made_at_ms: 0,
            seconds: 12.0,
            file: None,
        });
        let told = |c: &Case, nb: bool| {
            let d = run_details(c, &run("finished", &[]), nb);
            let rows = d.groups.iter().flat_map(|g| g.rows.iter());
            rows.filter(|r| r.name == if nb { "Meshkontroll" } else { "Mesh check" }).map(|r| r.value.clone()).collect::<Vec<_>>().join("|")
        };
        assert_eq!(
            told(&c, false),
            "fit to run on. At edges and in the thin layers at the walls 1 check is past its limit, as on nearly every part: max skewness 0.822 (good: at most 0.5)"
        );
        assert_eq!(
            told(&c, true),
            "egnet til å kjøre på. Ved kanter og i de tynne lagene langs veggene er 1 kontroll utenfor grensen sin, som på nesten alle deler: max skewness 0.822 (good: at most 0.5)"
        );
        // faces that lean too far between cells: to look at, with the others
        c.meshes.0[i].generated.as_mut().unwrap().quality.push(check("max_non_orthogonality", "Max non-orthogonality", "78.1°", "below 70°"));
        assert_eq!(told(&c, false), "2 checks to look at: max skewness 0.822 (good: at most 0.5); max non-orthogonality 78.1° (good: below 70°)");
        assert!(told(&c, true).starts_with("2 kontroller å se på: max skewness"), "{}", told(&c, true));
    }

    #[test]
    fn a_hot_part_is_told_over_the_flow_in_both_languages() {
        let mut c = steady(Level::Standard);
        c.setup.physics.0[0].energy = Some(serde_json::from_value(serde_json::json!({"initial_temperature": 293.15})).unwrap());
        let chip = serde_json::json!({"name": "Chip", "shape": {"type": "part", "part": "Part"}, "material": "Copper", "heat_source": {"type": "total", "value": 5.0}});
        c.setup.solids.add(serde_json::from_value(chip).unwrap());
        c.reports.add(CaseReport::highest_temperature("Chip"));
        let key = c.reports.by_name("Highest temperature of Chip").and_then(CaseReport::solver_key).unwrap();
        let samples: Vec<Sample> = iterations(300, three).into_iter().map(|s| Sample { surface_stats: vec![(key, 325.0)], ..s }).collect();
        for (lang, says) in [(Lang::En, " 31.85 K over the flow that comes in (6.370 K/W)."), (Lang::Nb, " 31,85 K over strømmen som kommer inn (6,370 K/W).")] {
            let (r, html) = page(&c, Some(run("finished", &samples)), lang);
            let first = &r.goals[0];
            let said = &first.standing.as_ref().unwrap().sentence;
            assert!(first.name == "Highest temperature of Chip" && said.ends_with(says) && html.contains(says.trim()), "{}: {said}", first.name);
        }
    }

    #[test]
    fn a_steady_run_counts_iterations_and_says_what_studio_says_of_its_values() {
        let c = steady(Level::Standard);
        let samples = iterations(300, three);
        let (r, html) = page(&c, Some(run("finished", &samples)), Lang::En);
        // it has no time to simulate, and its largest value on the way to the answer is no peak
        assert!(html.contains("<th>Iterations</th><td>300</td>") && !html.contains("Simulated time") && !html.contains(">Peak<"), "{html}");
        assert!(html.contains("<th>Cells</th><td>136\u{a0}590</td>"), "the run knows its cells");
        // each value stands where Studio's table says, in its words
        let ctx = run("finished", &samples).ctx.unwrap();
        let studio = rows(&c.reports_with_parameters(), &samples, Some(&ctx), "", End::of(RunKind::Steady, &c.stopping, None));
        for x in &studio {
            let g = r.goals.iter().find(|g| g.name == x.name).unwrap();
            let s = g.standing.as_ref().unwrap();
            assert_eq!((s.short.clone(), s.sentence.clone()), (trend_words(x), in_words(x, false)), "{}", x.name);
            assert_eq!((g.stats.latest, g.stats.mean), (x.latest, x.mean), "{}", x.name);
            assert!(html.contains(&s.value) && html.contains(&s.sentence), "{}", x.name);
        }
        let light = |n: &str| r.goals.iter().find(|g| g.name == n).unwrap().stats.light;
        assert_eq!([light("Drag force"), light("Side force"), light("Lift force")], [Light::Green, Light::Yellow, Light::Red]);
        // the one that still climbs is told, with what to do about it in a steady run
        let told: Vec<&Finding> = r.findings.iter().filter(|f| f.message.contains("Not settled")).collect();
        assert_eq!(told.len(), 1, "{:?}", r.findings);
        assert!(told[0].message.starts_with("\u{201c}Lift force\u{201d}: Not settled") && told[0].fix.as_deref().unwrap().starts_with("Run more iterations"), "{told:?}");
        assert!(r.notices[0].ends_with("have not settled."), "{:?}", r.notices);

        // the same page in Norwegian
        let (r, html) = page(&c, Some(run("finished", &samples)), Lang::Nb);
        assert!(
            html.contains("<th>Iterasjoner</th><td>300</td>")
                && html.contains("Har satt seg: den flyttet seg")
                && html.contains("over de siste 100 iterasjonene")
                && html.contains("Kjør flere iterasjoner"),
            "{html}"
        );
        assert!(r.goals.iter().all(|g| !g.standing.as_ref().unwrap().sentence.contains("moved")), "{:?}", r.goals);
    }

    /// A run whose values stand still in a flow that cannot be: the page says at its head that they are no
    /// result, and where the flow is wrong.
    #[test]
    fn a_wrong_flow_is_told_at_the_head_of_the_page() {
        let c = steady(Level::Standard);
        let samples = iterations(300, |_| [10.0, 0.0, 0.0]);
        let spot = EnergySpot { at: [1.0, 0.0, 0.25], speed: 471.0, times: 246.4, cells: 12, gained: None };
        let of = |lang| page(&c, Some(RunData { energy_spot: Some(&spot), ..run("finished", &samples) }), lang);
        let (r, html) = of(Lang::En);
        assert_eq!((r.fidelity, r.notices.len()), (Fidelity::Preview, 1));
        assert_eq!(r.notices[0], "The result cannot be used: the flow is wrong in 12 cells, which hold up to 246 times more energy than what drives it.");
        let f = r.findings.iter().find(|f| f.severity == Severity::Error).unwrap();
        assert!(f.message.starts_with("The flow is wrong in 12 cells") && f.message.contains("the flow moves at 471") && f.fix.as_ref().unwrap().contains("finer"), "{f:?}");
        assert!(html.contains("The result cannot be used") && html.contains(">Not to be used</span>") && !html.contains(">Rough answer</span>"));
        let (r, _) = of(Lang::Nb);
        assert!(r.notices[0].starts_with("Resultatet kan ikke brukes: strømmen er feil i 12 celler"), "{:?}", r.notices);
        // no cell alone, but the flow as a whole: the pressure rises through a pipe that nothing drives the water in
        let through = EnergySpot { times: 0.4, cells: 0, gained: Some(0.26), ..spot.clone() };
        let of = |lang| page(&c, Some(RunData { energy_spot: Some(&through), ..run("finished", &samples) }), lang).0;
        let r = of(Lang::En);
        assert_eq!(r.notices, ["The result cannot be used: the flow leaves with more energy than it came in with, by 26 % of what drives it."]);
        let f = r.findings.iter().find(|f| f.severity == Severity::Error).unwrap();
        assert!(!f.message.contains("worst at") && f.fix.as_ref().unwrap().contains("the same Base size and Surface size"), "{f:?}");
        assert!(of(Lang::Nb).notices[0].contains("strømmen går ut med mer energi enn den kom inn med, 26 % av det som driver den"));
        // a run that goes on is not judged, nor is one with a sound flow told off
        let (r, _) = page(&c, Some(RunData { energy_spot: Some(&spot), ..run("running", &samples) }), Lang::En);
        assert!(r.findings.iter().all(|f| f.severity != Severity::Error));
        assert!(page(&c, Some(run("finished", &samples)), Lang::En).0.notices[0].contains("every value has settled"));
    }

    #[test]
    fn the_coefficients_of_a_2d_section_say_that_they_divide_by_its_chord() {
        let pitch = ReportKind::MomentCoefficient {
            axis: [0.0, 0.0, 1.0],
            about: [0.0; 3],
            reference_area: RefArea::Auto,
            reference_length: None,
            reference_speed: None,
            reference_density: None,
        };
        let says = |section: bool, nb: bool| kind_definition(&pitch, section, nb);
        assert!(says(true, false).ends_with("A = chord × thickness, L = the chord") && says(true, true).ends_with("A = korde × tykkelse, L = korden"), "{}", says(true, true));
        assert!(says(false, false).ends_with("A = frontal area along X, L = reference length"), "{}", says(false, false));
    }

    #[test]
    fn a_norwegian_page_says_in_norwegian_what_a_value_is() {
        let drop = ReportKind::PressureDrop { from: vec![], to: vec![], pressure: PressureKind::Total, weighting: Weighting::MassFlow };
        assert_eq!(kind_definition(&drop, false, true), "fall i totaltrykk fra innløpene til utløpene (massestrømsmiddel)");
        assert_eq!(kind_definition(&drop, false, false), "drop in total pressure from the inlets to the outlets (mass flow average)");
        let mean = ReportKind::Statistic { of: "Drag force".into(), statistic: SampleStat::Mean, window: Window::LastSamples(100), unit: String::new() };
        assert_eq!(kind_definition(&mean, false, true), "middelverdi av \"Drag force\" over de siste 100 målingene");
        // each statistic has a word of its own, but those that are the same in both languages
        let labels = SurfaceStat::ALL.iter().map(|s| s.label()).chain(VolumeStat::ALL.iter().map(|s| s.label())).chain(SampleStat::ALL.iter().map(|s| s.label()));
        let labels = labels.chain(SystemQuantity::ALL.iter().map(|q| q.label())).chain([PressureKind::Total, PressureKind::Static].map(|p| p.label()));
        for l in labels.filter(|l| !["Integral", "Minimum", "RMS", "Sum", "MLUPS"].contains(l)) {
            assert_ne!(in_norwegian(l), l.to_lowercase(), "{l}");
        }
    }

    #[test]
    fn the_first_result_is_what_studio_answers_with() {
        let c = steady(Level::Standard);
        let samples = iterations(300, three);
        let ctx = run("finished", &samples).ctx.unwrap();
        let answer = crate::report_table::answer(&c, &rows(&c.reports_with_parameters(), &samples, Some(&ctx), "", RunKind::Steady), false, None).unwrap();
        let (r, _) = page(&c, Some(run("finished", &samples)), Lang::En);
        let first: Vec<&str> = r.goals.iter().take(answer.values.len()).map(|g| g.name.as_str()).collect();
        assert_eq!(first, answer.values.iter().map(|f| f.report.as_str()).collect::<Vec<_>>());
        assert_eq!(r.goals[0].standing.as_ref().unwrap().value, answer.values[0].value);
    }

    #[test]
    fn a_report_after_one_split_by_surface_keeps_its_own_values() {
        let mut c = steady(Level::Standard);
        let mut by_wall = CaseReport::new(
            "Wall pressure",
            ReportKind::Surface {
                statistic: SurfaceStat::AreaAverage,
                field: fluidcraft::reports::pressure(),
                parts: vec!["Left".into(), "Right".into()],
                field_unit: "Pa".into(),
            },
        );
        by_wall.per_surface = true;
        c.reports.0.insert(0, by_wall);
        let list = c.reports_with_parameters();
        assert_eq!(list.iter().take(3).map(|r| r.name.as_str()).collect::<Vec<_>>(), ["Wall pressure", "Wall pressure: Left", "Wall pressure: Right"]);
        let key = |i: usize| list.get(i).unwrap().solver_key().unwrap();
        let mut samples = iterations(300, |_| [11.39, 2.0, 3.0]);
        for s in &mut samples {
            s.surface_stats = vec![(key(0), 150.0), (key(1), 100.0), (key(2), 200.0)];
        }
        let (r, html) = page(&c, Some(run("finished", &samples)), Lang::En);
        let latest = |n: &str| r.goals.iter().find(|g| g.name == n).unwrap().stats.latest.unwrap();
        assert_eq!([latest("Wall pressure"), latest("Wall pressure: Left"), latest("Wall pressure: Right")], [150.0, 100.0, 200.0]);
        assert_eq!([latest("Drag force"), latest("Side force"), latest("Lift force")], [11.39, 2.0, 3.0]);
        // a surface has a row under the report it belongs to, and no card
        let names: Vec<&str> = r.goals.iter().map(|g| g.name.as_str()).collect();
        let at = names.iter().position(|n| *n == "Wall pressure").unwrap();
        assert_eq!(names[at + 1..at + 3], ["Wall pressure: Left", "Wall pressure: Right"]);
        assert_eq!(html.matches("<div class=\"card\">").count(), c.reports.len());
        assert!(html.contains("<td class=\"under\">Wall pressure: Left"), "{html}");
        // studies compare the case's own reports, each by its own value
        let stored = StoredRun {
            dir: Default::default(),
            manifest: fluidcraft_case::results::RunManifest::new(1, "fv_rans"),
            case: c.clone(),
            samples: samples.clone(),
            ctx: run("finished", &samples).ctx,
            panels: None,
            residuals: vec![],
            recorder: Recorder::stored(&c, Default::default()),
            boundaries: None,
            given: 0,
        };
        let means = stored.goal_means();
        assert_eq!(means.keys().map(String::as_str).collect::<Vec<_>>(), {
            let mut v: Vec<&str> = c.reports.iter().map(|r| r.name.as_str()).collect();
            v.sort();
            v
        });
        assert!((means["Lift force"] - 3.0).abs() < 1e-9 && (means["Wall pressure"] - 150.0).abs() < 1e-9, "{means:?}");
    }

    #[test]
    fn the_time_and_memory_of_the_run_are_not_judged_as_results() {
        let mut c = steady(Level::Standard);
        c.reports.add(CaseReport::new("Elapsed time", ReportKind::System { quantity: SystemQuantity::ElapsedTime }));
        let key = c.reports.by_name("Elapsed time").unwrap().solver_key().unwrap();
        let mut samples = iterations(300, |k| [11.39 * (1.0 + (-k / 20.0).exp()), 0.0, 0.0]);
        for s in &mut samples {
            s.surface_stats = vec![(key, 0.4 * s.step as f64)];
        }
        let (r, _) = page(&c, Some(run("finished", &samples)), Lang::En);
        let of = |n: &str| r.goals.iter().find(|g| g.name == n).unwrap();
        assert_eq!((of("Elapsed time").stats.light, of("Elapsed time").stats.latest), (Light::Grey, Some(120.0)));
        assert!(r.findings.iter().all(|f| !f.message.contains("Elapsed time")), "{:?}", r.findings);
        // a side force of exactly 0 is the same at every step, not "too few steps"
        assert_eq!((of("Side force").stats.light, of("Side force").standing.as_ref().unwrap().short.as_str()), (Light::Green, "constant"));
        assert_eq!(r.fidelity, Fidelity::Draft, "{:?}", r.notices);
    }

    #[test]
    fn the_badge_says_how_far_to_trust_the_run() {
        let samples = iterations(300, |k| [11.39 * (1.0 + (-k / 20.0).exp()), 0.0, 0.0]);
        let of = |c: &Case, state: &str| page(c, Some(run(state, &samples)), Lang::En);
        // settled on a mesh that is not coarse: right as far as one run can tell
        let (r, html) = of(&steady(Level::Standard), "finished");
        assert!(html.contains("b-draft") && html.contains(">Not verified<"), "{html}");
        assert_eq!(r.notices[0], "Not verified: every value has settled and the mesh is not coarse, but no mesh study has been done.");
        // the coarse mesh of a Draft run, whatever its values do
        let (r, html) = of(&steady(Level::Draft), "finished");
        assert!(html.contains("b-preview") && html.contains(">Rough answer<"), "{html}");
        assert_eq!(r.notices[0], "Rough answer: it ran at Draft, on a coarse mesh.");
        assert!(html.contains("<th>Fidelity</th><td>Draft</td>"), "{html}");
        let (r, _) = of(&steady(Level::Standard), "stopped");
        assert_eq!(r.notices[0], "Rough answer: the run was stopped before its end.");
        // a run that failed has nothing to trust, and a case that has not run nothing to say so of
        let (r, html) = of(&steady(Level::Standard), "failed");
        assert!(html.contains("b-failed\">The run failed<") && r.notices[0].starts_with("The run failed"), "{:?}", r.notices);
        let (r, html) = page(&steady(Level::Standard), None, Lang::En);
        assert!(!html.contains("class=\"badge") && html.contains("No results to show"), "{html}");
        assert_eq!(r.notices, ["The case has not been run: this is its set-up."]);
        // runs on three meshes give the numerical uncertainty, two a first idea of it
        let c = steady(Level::Standard);
        let on = |drag: &[f64]| {
            let grids: Vec<(f64, f64)> = drag.iter().enumerate().map(|(k, f)| (0.5f64.powi(k as i32), *f)).collect();
            let inputs = Inputs {
                case: &c,
                case_path: None,
                part_size: None,
                run: Some(run("finished", &samples)),
                figures: vec![],
                lang: Lang::En,
                title: None,
                hidden_plots: vec![],
                uncertainty: vec![fluidcraft_report::uncertainty::estimate("Drag force", "N", &grids, None, 2.0)],
            };
            build(inputs)
        };
        let r = on(&[12.0, 11.6, 11.5]);
        assert_eq!(r.fidelity, Fidelity::Verified);
        assert_eq!(
            r.notices,
            [
                "Verified: every value has settled, and runs on three meshes give the numerical uncertainty.",
                "The numerical uncertainty is below. It says nothing of errors in the models."
            ]
        );
        let r = on(&[12.0, 11.6]);
        assert_eq!(r.fidelity, Fidelity::Draft);
        assert!(r.notices[0].ends_with("but only two meshes tell how far the values hang on them.") && r.notices[1].contains("a first idea"), "{:?}", r.notices);
        // further from each other the finer they are: nobody knows where it ends
        let r = on(&[12.0, 11.6, 10.4]);
        assert_eq!(r.fidelity, Fidelity::Draft);
        assert!(r.notices[1].contains("too large"), "{:?}", r.notices);
        // a Draft stays a rough answer, whatever is known of its mesh
        let rough = trust(&steady(Level::Draft), &r.run, None, &r.goals.iter().collect::<Vec<_>>(), Studied::Yes, false);
        assert_eq!(rough.0, Fidelity::Preview);
    }

    #[test]
    fn a_run_names_the_criterion_that_ended_it_and_no_criterion_of_another_kind_of_run() {
        let mut c = steady(Level::Standard);
        c.stopping = ObjectList(vec![StopCriterion::new(StopKind::Steps { steps: 300 }), StopCriterion::new(StopKind::FlowThroughs { passes: 3.0 })]);
        let steps = c.stopping.0[0].name.clone();
        let samples = iterations(300, three);
        let mut data = run("finished", &samples);
        data.reason = Some(steps.clone());
        let (r, html) = page(&c, Some(data), Lang::En);
        assert_eq!(r.run.reason.as_deref(), Some(format!("{steps}: 300 iterations").as_str()));
        assert!(html.contains("<td class=\"n\">300 iterations</td>") && !html.contains("flow-throughs</td>"), "{html}");
        // a reason that is no criterion stays as it is
        assert_eq!(ended_by(&c, "stopped by the user", false), "stopped by the user");
        // and a Norwegian report has both in Norwegian, but for the criterion's name and what a solver says
        let nb = |why: &str| ended_by(&c, why, true);
        assert_eq!(nb(&steps), format!("{steps}: 300 iterasjoner"));
        assert_eq!(nb("stopped by the user"), "stoppet av brukeren");
        assert_eq!([nb("Step: 1 iteration done"), nb("200 more time steps done")], ["1 iterasjon, som bedt om", "200 tidssteg, som bedt om"]);
        assert_eq!(nb("the flow was lost after 12 steps"), "the flow was lost after 12 steps");
    }

    /// What a run went on is told, and not at length why a graphics card could not take it.
    #[test]
    fn the_device_of_a_run_is_told_without_the_solvers_reasons() {
        let c = steady(Level::Standard);
        let samples = iterations(300, three);
        let of = |device: &str| page(&c, Some(RunData { device: device.into(), ..run("finished", &samples) }), Lang::En).0.run.device;
        assert_eq!(of("CPU (GPU not used: the GPU solver does not have: transported scalars)"), "CPU");
        assert_eq!(of("NVIDIA GeForce RTX 4070 (Vulkan)"), "NVIDIA GeForce RTX 4070 (Vulkan)");
    }

    #[test]
    fn warnings_and_advice_set_aside_are_told() {
        let mut c = steady(Level::Standard);
        let rule = "bp.convergence.settled";
        c.accepted =
            vec![fluidcraft_advisor::Accepted { rule: rule.into(), node: fluidcraft_case::NodePath("reports/Lift force".into()), reason: "only the drag counts here".into() }];
        let samples = iterations(300, three);
        let mut data = run("finished", &samples);
        data.summary = "Pressure-based solver; 136590 cells; steady; warning: a wall stands still in a rotating zone; its blades do not";
        let (r, html) = page(&c, Some(data), Lang::En);
        // the page opens with how many there are, and where
        let warnings = r.findings.iter().filter(|f| f.severity == Severity::Warning).count();
        assert!(warnings >= 1);
        let line = format!("<a href=\"#findings\">{} warning", warnings);
        assert!(html.contains(&line) && html.find(&line) < html.find("id=\"results\""), "{html}");
        // what the run noted when it started is there whole
        assert!(r.findings.iter().any(|f| f.severity == Severity::Info && f.message == "a wall stands still in a rotating zone; its blades do not"), "{:?}", r.findings);
        // the advice by its title, where it was given and why it was set aside
        let title = fluidcraft_advisor::rule(rule).unwrap().title;
        assert!(html.contains(&format!("{} (Lift force): only the drag counts here", fluidcraft_report::html::esc(title))), "{html}");
    }

    #[test]
    fn a_page_for_others_does_not_name_the_users_home_folder() {
        let home = std::env::var_os("HOME").or_else(|| std::env::var_os("USERPROFILE")).map(std::path::PathBuf::from).filter(|h| h.is_absolute() && h.parent().is_some());
        let Some(home) = home else { return };
        let file = home.join("FluidCraft").join("car.fluidcraft.toml");
        assert_eq!(page_path(&file), Path::new("~").join("FluidCraft").join("car.fluidcraft.toml").display().to_string());
        let elsewhere = Path::new("cases").join("car.fluidcraft.toml");
        assert_eq!(page_path(&elsewhere), elsewhere.display().to_string());
        let c = steady(Level::Standard);
        let samples = iterations(60, three);
        let mut data = run("finished", &samples);
        data.stored = Some(home.join("FluidCraft").join("out").join("runs").join("001").display().to_string());
        let inputs =
            Inputs { case: &c, case_path: Some(&file), part_size: None, run: Some(data), figures: vec![], lang: Lang::En, title: None, hidden_plots: vec![], uncertainty: vec![] };
        let html = render(&build(inputs));
        assert!(!html.contains(home.to_str().unwrap()) && html.contains("~"), "{html}");
    }

    #[test]
    fn a_mesh_with_sizes_of_its_own_has_no_fidelity_to_name() {
        let mut c = steady(Level::Standard);
        let name = c.solver.mesh.clone();
        for m in c.meshes.0.iter_mut().filter(|m| m.name == name) {
            if let MeshKind::Polyhedral { source: PolySource::Automated { base_size, .. } } = &mut m.kind {
                *base_size = 0.5;
            }
        }
        let samples = iterations(300, |k| [11.39 * (1.0 + (-k / 20.0).exp()), 0.0, 0.0]);
        let (_, html) = page(&c, Some(run("finished", &samples)), Lang::En);
        assert!(!html.contains("<th>Fidelity</th>") && html.contains(">Not verified<"), "{html}");
    }
}
