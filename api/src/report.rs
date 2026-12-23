// SPDX-License-Identifier: AGPL-3.0-or-later
//! Builds the HTML report of a case and its run ([`fluidcraft_report::Report`]). Studio and the
//! `report.html` command both call [`build`], so the report is the same whoever asks for it.
//!
//! Every setting the run used is listed with its source: "user" when it differs from
//! FluidCraft's default, "default" when untouched, and "auto" with the rule and its inputs when
//! FluidCraft computed it (grid, cell size, time step, Reynolds number, LES switch).

use fluidcraft::case::{Case, Logic, RefArea, ReportContext, ReportKind, SolverMethod, XAxis};
use fluidcraft::tunnel::{bytes_per_cell, collision_name, lattice_speed, layout, InitMode, Sample, TunnelOpts, U_LAT};
use fluidcraft_case::results::PanelRecord;
use fluidcraft_motion::panels::{Panel, PanelHistory};
use fluidcraft_report::sections::PanelSection;
use fluidcraft_report::goals::{ConvergenceRule, GoalStats};
use fluidcraft_report::html::num;
use fluidcraft_report::text::t;
use fluidcraft_report::{source, Fidelity, Figure, Finding, Goal, Lang, Light, Report, RunDetails, RunGroup, RunInfo, RunRow, Setting, Severity, Source, Stamp};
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
        crate::surface_reports::read_into(dir, &mut samples)?;
        // the reference values the run kept; runs from before 0.10 kept none, and their
        // reference area is recovered from Fx/Cd = ½ ρ U² A
        let ctx = match &manifest.reference {
            Some(r) => Some(ReportContext::new(r.density, r.speed, r.area, r.length).with_statics(r.reports.iter().map(|(n, v)| (n.as_str(), *v)))),
            None => {
                let o = case.tunnel_opts();
                let q = 0.5 * o.rho * o.speed * o.speed;
                let area = samples.iter().filter(|s| s.cd.is_finite() && s.cd.abs() > 1e-12 && s.force[0].is_finite()).map(|s| s.force[0] / (q * s.cd)).find(|a| a.is_finite() && *a > 0.0);
                (fx.is_some() && q > 0.0).then_some(()).and(area).map(|a| ReportContext::new(o.rho, o.speed, a, a.sqrt()))
            }
        };
        let read = case.residual_normalisation();
        let residuals = fluidcraft_case::results::read_residuals(dir).map(|v| v.iter().map(|l| crate::run::ResidualRow::of_line(l, read)).collect()).unwrap_or_default();
        Ok(StoredRun { dir: dir.to_path_buf(), manifest, case, samples, ctx, panels: None, residuals })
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
        let dir = match n {
            Some(n) => runs.into_iter().find(|r| r.0 == n).map(|r| r.1).ok_or_else(|| format!("no run {n} in {}", output.display()))?,
            None => runs.into_iter().last().map(|r| r.1).ok_or_else(|| format!("no runs in {} yet", output.display()))?,
        };
        StoredRun::load(&dir)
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
}

fn src_of<T: PartialEq>(v: T, default: T) -> Source {
    if v == default {
        source::default()
    } else {
        Source::User
    }
}

/// The settings the run used, with their sources.
pub fn settings(case: &Case, part_size: Option<[f64; 3]>, nb: bool) -> Vec<Setting> {
    let d = TunnelOpts::default();
    let o = case.tunnel_opts();
    let (phys, mesh, solver, run) = if nb { ("Fysikk", "Mesh", "Løser", "Kjøring") } else { ("Physics", "Mesh", "Solver", "Run") };
    let mut v = vec![Setting::new(phys, if nb { "Innløpshastighet" } else { "Inlet speed" }, num(o.speed), "m/s", src_of(o.speed, d.speed))];
    // the fluid is the setup's material: the library's as it is (the default), else yours
    match case.tunnel_material() {
        Some(m) => {
            let src = if fluidcraft_case::setup::material(&m.name).is_some_and(|l| l.density == m.density && l.viscosity == m.viscosity) { source::default() } else { Source::User };
            v.push(Setting::new(phys, if nb { "Fluid (materiale)" } else { "Fluid (material)" }, m.name.clone(), "", src.clone()));
            v.push(Setting::new(phys, if nb { "Tetthet" } else { "Density" }, num(m.density), "kg/m³", src.clone()));
            v.push(Setting::new(phys, if nb { "Dynamisk viskositet" } else { "Dynamic viscosity" }, num(m.viscosity), "Pa·s", src.clone()));
            v.push(Setting::new(phys, if nb { "Kinematisk viskositet" } else { "Kinematic viscosity" }, num(m.nu()), "m²/s", src));
        }
        None => {
            v.push(Setting::new(phys, if nb { "Kinematisk viskositet" } else { "Kinematic viscosity" }, num(o.nu), "m²/s", src_of(o.nu, d.nu)));
            v.push(Setting::new(phys, if nb { "Tetthet" } else { "Density" }, num(o.rho), "kg/m³", src_of(o.rho, d.rho)));
        }
    }
    v.push(Setting::new(phys, if nb { "Skala fra STL til meter" } else { "Scale from STL to metres" }, num(o.scale), "", src_of(o.scale, d.scale)));
    let init = match o.init.mode {
        InitMode::Rest => "rest",
        InitMode::Freestream => "freestream",
        InitMode::Precursor => "precursor",
    };
    v.push(Setting::new(run, if nb { "Startfelt" } else { "Initial field" }, init, "", src_of(o.init.mode, d.init.mode)));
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
        m => v.push(Setting::new(solver, if nb { "Metode" } else { "Method" }, m.describe(), "", Source::User)),
    }
    for c in case.stopping.iter().filter(|c| c.enabled) {
        let logic = if c.logic == Logic::And { " (AND)" } else { "" };
        v.push(Setting::new(run, if nb { "Stoppkriterium" } else { "Stopping criterion" }, format!("{}{logic}", c.kind.describe()), "", Source::User));
    }
    let Some(size) = part_size else { return v };
    if !matches!(case.solver.method, SolverMethod::Lbm { .. }) {
        return v;
    }
    let size = size.map(|x| x * o.scale);
    let l = size[1].max(size[2]);
    let (dims, dx) = layout(size, o.cells, o.domain.as_ref());
    let cells: usize = dims.iter().product();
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
        format!("{} × {} × {} = {} {}", dims[0], dims[1], dims[2], cells, if nb { "celler" } else { "cells" }),
        "",
        source::auto(
            "lbm.tunnel_layout",
            if nb { "tunnel rundt parten: 2 L oppstrøms, 5 L nedstrøms, 1,5 L til sidene" } else { "tunnel around the part: 2 L upstream, 5 L downstream, 1.5 L to the sides" },
            &[s("L", l), s("Δx", dx)],
        ),
    ));
    v.push(Setting::new(
        mesh,
        if nb { "Minne" } else { "Memory" },
        num((cells * bytes_per_cell(o.collision, o.precision)) as f64 / 1e9),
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
            match (nb, u_lat < U_LAT) {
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
        if tau < 0.51 {
            "Smagorinsky LES"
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
    v.push(Setting::new(
        run,
        if nb { "Gjennomstrømningstid" } else { "Flow-through time" },
        num(dims[0] as f64 * dx / o.speed),
        "s",
        source::auto("tunnel.flow_through_time", if nb { "tunnellengde / U" } else { "tunnel length / U" }, &[s("length", dims[0] as f64 * dx), s("U", o.speed)]),
    ));
    v
}

/// What report `r` measures, in words, with the named surfaces it is taken on.
fn definition(r: &fluidcraft::case::Report, nb: bool) -> String {
    let base = kind_definition(&r.kind, nb);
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

fn kind_definition(k: &ReportKind, nb: bool) -> String {
    let dir = |d: &[f64; 3]| fluidcraft::case::axis_name(*d).map(String::from).unwrap_or_else(|| format!("({}, {}, {})", num(d[0]), num(d[1]), num(d[2])));
    // the reference values a coefficient divides by: its own where it sets them
    let area = |a: &RefArea| match a {
        RefArea::Auto if nb => "A = frontareal langs X".to_string(),
        RefArea::Auto => "A = frontal area along X".to_string(),
        RefArea::Value(a) => format!("A = {} m²", num(*a)),
        RefArea::Report { report } if nb => format!("A = rapporten «{report}»"),
        RefArea::Report { report } => format!("A = report \"{report}\""),
    };
    let flow = |speed: &Option<f64>, density: &Option<f64>| {
        let mut s = String::new();
        if let Some(u) = speed {
            s += &format!(", U = {} m/s", num(*u));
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
                None => format!("({}, {}, {}) m", num(at[0]), num(at[1]), num(at[2])),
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
                format!("angrepspunktet for kraften langs {} i planet {} = {}", dir(direction), plane.axis.label(), num(plane.value))
            } else {
                format!("centre of pressure of the force along {} on the plane {} = {}", dir(direction), plane.axis.label(), num(plane.value))
            }
        }
        ReportKind::Volume { statistic, field, parts, .. } => {
            let of = if statistic.uses_field() { format!(" {} {}", if nb { "av" } else { "of" }, field.label()) } else { String::new() };
            format!("{}{of} {} {}", statistic.label().to_lowercase(), if nb { "i" } else { "in" }, parts.join(", "))
        }
        ReportKind::System { quantity } => format!("{} {}", if nb { "kjøringens" } else { "the run's" }, quantity.label().to_lowercase()),
        ReportKind::Moment { axis, about } => {
            let p = format!("({}, {}, {}) m", num(about[0]), num(about[1]), num(about[2]));
            if nb {
                format!("moment om {} gjennom {p}", dir(axis))
            } else {
                format!("moment about {} through {p}", dir(axis))
            }
        }
        ReportKind::MomentCoefficient { axis, about, reference_area, reference_length, reference_speed, reference_density } => {
            let p = format!("({}, {}, {}) m", num(about[0]), num(about[1]), num(about[2]));
            let a = area(reference_area);
            let l = reference_length.map(|l| format!("L = {} m", num(l))).unwrap_or_else(|| if nb { "L = referanselengde".into() } else { "L = reference length".into() });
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
            format!("{}{of} {} {}", statistic.label().to_lowercase(), if nb { "på" } else { "on" }, parts.join(", "))
        }
        ReportKind::Expression { expression, .. } => format!("{} {expression}", if nb { "uttrykket" } else { "the expression" }),
        ReportKind::Statistic { of, statistic, window, .. } => {
            if nb {
                format!("{} av \"{of}\" over {}", statistic.label().to_lowercase(), window.describe())
            } else {
                format!("{} of \"{of}\" over {}", statistic.label().to_lowercase(), window.describe())
            }
        }
        ReportKind::PressureDrop { from, to, pressure, weighting } => {
            let side = |v: &Vec<String>, auto: &str| if v.is_empty() { auto.to_string() } else { v.join(", ") };
            let (inlets, outlets) = if nb { ("innløpene", "utløpene") } else { ("the inlets", "the outlets") };
            if nb {
                format!("fall i {} fra {} til {} ({})", pressure.label().to_lowercase(), side(from, inlets), side(to, outlets), weighting.label().to_lowercase())
            } else {
                format!("drop in {} from {} to {} ({})", pressure.label().to_lowercase(), side(from, inlets), side(to, outlets), weighting.label().to_lowercase())
            }
        }
    }
}

/// The report of the case and its run.
pub fn build(i: Inputs) -> Report {
    let nb = i.lang == Lang::Nb;
    let c = i.case;
    let o = c.tunnel_opts();
    let case_text = c.to_toml().unwrap_or_default();
    let part_bytes = (!o.stl.as_os_str().is_empty()).then(|| std::fs::read(&o.stl).ok()).flatten();
    let mut stamp = Stamp::new(env!("CARGO_PKG_VERSION"), &case_text, part_bytes.as_deref());
    stamp.case_file = i.case_path.map(|p| p.display().to_string());
    stamp.part_file = (!o.stl.as_os_str().is_empty()).then(|| o.stl.display().to_string());

    let part_name = o.stl.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    let title = i.title.clone().unwrap_or_else(|| {
        let base = if nb { "Simuleringsrapport" } else { "Simulation report" };
        if part_name.is_empty() {
            base.into()
        } else {
            format!("{base}: {part_name}")
        }
    });

    let mut summary = vec![];
    if !part_name.is_empty() {
        summary.push(("Part".to_string(), part_name.clone()));
    }
    // the setup's material, by name, with its values
    let fluid = match c.tunnel_material() {
        Some(m) => format!("{} (ρ = {} kg/m³, μ = {} Pa·s)", m.name, num(m.density), num(m.viscosity)),
        None => format!("ν = {} m²/s, ρ = {} kg/m³", num(o.nu), num(o.rho)),
    };
    summary.push(("Fluid".into(), fluid));
    summary.push((if nb { "Innløpshastighet" } else { "Inlet speed" }.into(), format!("{} m/s", num(o.speed))));
    summary.push((if nb { "Løser" } else { "Solver" }.into(), c.solver.method.describe()));
    if let Some(m) = c.active_mesh() {
        summary.push(("Mesh".into(), format!("{} ({})", m.name, m.kind.describe())));
    }

    let rule = ConvergenceRule::default();
    let mut goals = vec![];
    let mut plots = vec![];
    let mut run_info = RunInfo { state: t(i.lang, "not_run").into(), ..Default::default() };
    if let Some(r) = &i.run {
        run_info = RunInfo {
            state: r.state.clone(),
            reason: r.reason.clone(),
            steps: r.samples.last().map_or(0, |s| s.step),
            simulated_time_s: r.samples.last().map_or(0.0, |s| s.time),
            wall_time_s: r.wall_s,
            device: r.device.clone(),
            stored: r.stored.clone(),
        };
        if let Some(ctx) = r.ctx {
            let tt: Vec<f64> = r.samples.iter().map(|s| s.time).collect();
            let reports = c.reports_with_parameters();
            let series = fluidcraft::reports::Series::new(&reports, r.samples, &ctx);
            for rep in c.reports.iter() {
                // (by name: `reports` also has one for each surface of a report split by surface)
                let Some(own) = series.of(&rep.name) else { continue };
                // in the report's display unit (the convergence light is relative)
                let f = rep.shown_factor();
                let y: Vec<f64> = own.iter().map(|v| v / f).collect();
                goals.push(Goal { name: rep.name.clone(), unit: rep.shown_unit(), definition: definition(rep, nb), stats: GoalStats::of(&tt, &y, rule), transient: false });
            }
            // the plots as Studio and plot.render draw them: their style, a second axis for a
            // report in another unit (XY plots are drawn from fields, which report.html adds)
            for m in c.monitors.iter().filter(|m| m.xy.is_none() && m.histogram.is_none() && m.in_report && !i.hidden_plots.contains(&m.name)) {
                // a steady run's plots count iterations
                let kind = c.solver.method.run_kind();
                let mut plot = crate::plots::monitor_plot(c, m, kind, r.samples, Some(&ctx), r.residuals);
                if nb {
                    plot.x_label = match m.x_axis {
                        _ if kind == fluidcraft::case::RunKind::Steady => "iterasjon",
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
    findings.extend(mach_finding(c, nb));
    for g in goals.iter().filter(|g| g.stats.light == Light::Red) {
        findings.push(Finding {
            severity: Severity::Warning,
            message: if nb {
                format!("«{}» har ikke konvergert: middelverdien flytter seg fortsatt.", g.name)
            } else {
                format!("\u{201c}{}\u{201d} has not converged: its mean is still moving.", g.name)
            },
            fix: Some(if nb {
                "Kjør lenger (flere gjennomstrømninger), eller legg til et stoppkriterium «rapport konvergert».".into()
            } else {
                "Run longer (more flow-throughs), or add a \u{201c}report converged\u{201d} stopping criterion.".into()
            }),
        });
    }

    // hull panel pressures, from the pressures the run recorded on the case's panels
    let (panels, panel_findings) = i.run.as_ref().map_or((None, vec![]), |r| panel_section(c, r, nb));
    findings.extend(panel_findings);

    // fidelity, by a rule that is printed with it
    let lbm_cells = c.lattice_cells();
    let all_green = !goals.is_empty() && goals.iter().all(|g| g.stats.light == Light::Green);
    let coarse = lbm_cells.is_some_and(|n| n < PREVIEW_CELLS);
    let fidelity = if all_green && !coarse && run_info.state == "finished" { Fidelity::Draft } else { Fidelity::Preview };
    let why = match (fidelity, coarse, all_green) {
        (Fidelity::Draft, _, _) => {
            if nb {
                "alle mål er konvergert og meshet er ikke grovt, men det er ikke gjort mesh- eller tidsstegstudie".to_string()
            } else {
                "every goal converged and the mesh is not coarse, but no mesh or time-step study has been done".to_string()
            }
        }
        (_, true, _) => {
            if nb {
                format!("færre enn {PREVIEW_CELLS} celler over parten")
            } else {
                format!("fewer than {PREVIEW_CELLS} cells across the part")
            }
        }
        (_, _, false) => {
            if nb {
                "ikke alle mål har konvergert".into()
            } else {
                "not every goal has converged".into()
            }
        }
        _ => {
            if nb {
                "kjøringen ble ikke fullført".into()
            } else {
                "the run did not finish".into()
            }
        }
    };
    let notices = vec![
        if nb { format!("Nivå satt automatisk: {why}.") } else { format!("Fidelity set automatically: {why}.") },
        if nb {
            "Enkelttilfelle uten usikkerhetsestimat: ikke grunnlag for godkjenning.".into()
        } else {
            "Single case without an uncertainty estimate: not a basis for approval.".into()
        },
    ];

    Report {
        title,
        lang: i.lang,
        fidelity,
        notices,
        stamp,
        run: run_info,
        run_details: i.run.as_ref().map(|r| run_details(c, r, nb)),
        summary,
        settings: settings(c, i.part_size, nb),
        goals,
        plots,
        figures: i.figures,
        findings,
        panels,
        health: vec![],
        resolution: resolution(c, i.part_size, None, nb),
        uncertainty: vec![],
    }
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
    let row = |name: &str, value: String| RunRow { name: name.into(), value, yours: None };
    let not_measured = if nb { "ikke målt" } else { "not measured" };
    let steady = c.solver.method.run_kind() == fluidcraft::case::RunKind::Steady;
    let steps = r.samples.last().map_or(0, |s| s.step);

    // what the system reports of the case measured through the run
    let system = |q: Q| -> Vec<f64> {
        let Some(ctx) = r.ctx else { return vec![] };
        let reports = c.reports_with_parameters();
        let series = fluidcraft::reports::Series::new(&reports, r.samples, &ctx);
        let mut all = vec![];
        for rep in c.reports.iter().filter(|r| matches!(&r.kind, ReportKind::System { quantity } if *quantity == q)) {
            all.extend(series.of(&rep.name).iter().flat_map(|v| v.iter().copied()).filter(|v| v.is_finite()));
        }
        all
    };

    // the mesh
    let mut mesh = vec![];
    let generated = c.active_mesh().filter(|_| !matches!(c.solver.method, SolverMethod::Lbm { .. })).and_then(|m| m.generated.as_ref().map(|g| (m, g)));
    if let Some((m, g)) = generated {
        mesh.push(row("Mesh", m.name.clone()));
        mesh.push(row(if nb { "Celler" } else { "Cells" }, g.cells.to_string()));
        let bad: Vec<String> = g.quality.iter().filter(|q| !q.ok).map(fluidcraft::case::MeshCheck::to_look_at).collect();
        let check = match (g.quality.is_empty(), bad.len()) {
            (true, _) => (if nb { "ikke kontrollert" } else { "not checked" }).to_string(),
            (false, 0) => (if nb { "alle kontroller er innenfor det løseren takler godt" } else { "every check is within what the solver handles well" }).to_string(),
            (false, n) => {
                let head = if nb { format!("{n} kontroller å se på") } else { format!("{n} check{} to look at", if n == 1 { "" } else { "s" }) };
                format!("{head}: {}", bad.join("; "))
            }
        };
        mesh.push(row(if nb { "Meshkontroll" } else { "Mesh check" }, check));
    } else if let Some(n) = system(Q::CellCount).into_iter().fold(None, |a: Option<f64>, v| Some(a.map_or(v, |x| x.max(v)))) {
        mesh.push(row(if nb { "Celler" } else { "Cells" }, num(n)));
    } else if let Some(cells) = c.lattice_cells() {
        mesh.push(row(if nb { "Celler" } else { "Cells" }, cells.to_string()));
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
    let count = if steady { if nb { "Iterasjoner" } else { "Iterations" } } else if nb { "Tidssteg" } else { "Time steps" };
    let mut timing = vec![row(count, steps.to_string())];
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
        .map(|(name, orders)| RunRow { name: name.clone(), value: if nb { format!("{} størrelsesordener", num(*orders)) } else { format!("{} orders of magnitude", num(*orders)) }, yours: None })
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
    let (speed, pct) = (format!("{:.0}", s.speed.abs()), format!("{:.0}", 50.0 * m * m));
    let (message, fix) = if nb {
        let mach = format!("{m:.2}").replace('.', ",");
        let gas = if air { "i luft ved 15 °C".to_string() } else { format!("i «{}», regnet som luft ved 15 °C", s.fluid) };
        let what = if m < SHOCKS_FROM_MACH { format!("tetthetsendringer på omtrent {pct} %") } else { "tetthetsendringene og sjokkbølgene i en så rask strømning".to_string() };
        (
            format!("Strømningen har Mach {mach} ({speed} m/s {gas}). Denne løseren holder tettheten konstant, så resultatet tar ikke med {what}."),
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
            format!("The flow is at Mach {m:.2} ({speed} m/s {gas}). This solver keeps the density constant, so this result leaves out {what}."),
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
        (false, Some(s)) => format!("From the pressures the run recorded on {n} panels of about {s} m, t = {} to {} s ({k} time steps); {wet_count} of them got wet.", num(t0), num(t1)),
        (false, None) => format!("From the pressures the run recorded on {n} panels, t = {} to {} s ({k} time steps); {wet_count} of them got wet.", num(t0), num(t1)),
        (true, Some(s)) => format!("Fra trykkene kjøringen registrerte på {n} paneler på omtrent {s} m, t = {} til {} s ({k} tidssteg); {wet_count} av dem ble våte.", num(t0), num(t1)),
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
    let (_, dx) = layout(size, o.cells, o.domain.as_ref());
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
        };
        let r = build(Inputs { case: &case, case_path: None, part_size: Some([0.3, 0.1, 0.1]), run: Some(run), figures: vec![], lang: Lang::En, title: None, hidden_plots: vec![] });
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
        let nb = build(Inputs { case: &case, case_path: None, part_size: Some([0.3, 0.1, 0.1]), run: None, figures: vec![], lang: Lang::Nb, title: None, hidden_plots: vec![] });
        assert!(fluidcraft_report::html::render(&nb).contains("Innstillinger og hvor de kommer fra"));
    }

    #[test]
    fn the_pressure_based_gas_is_a_finding_only_where_shock_waves_can_form() {
        let mut case = Case::default();
        case.solver.method = SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        let all = |case: &Case, lang| build(Inputs { case, case_path: None, part_size: Some([0.3, 0.1, 0.1]), run: None, figures: vec![], lang, title: None, hidden_plots: vec![] }).findings;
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
        let mach = |case: &Case, lang| build(Inputs { case, case_path: None, part_size: Some([0.3, 0.1, 0.1]), run: None, figures: vec![], lang, title: None, hidden_plots: vec![] }).findings.into_iter().find(|f| f.message.contains("Mach"));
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
        let all = |case: &Case, lang| build(Inputs { case, case_path: None, part_size: Some([0.3, 0.1, 0.1]), run: None, figures: vec![], lang, title: None, hidden_plots: vec![] }).findings;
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
        let run = |state: &str, panels: Option<&'static PanelRecord>| RunData { state: state.into(), reason: None, samples: &[], ctx: None, wall_s: 1.0, device: "cpu".into(), stored: None, panels, residuals: &[] };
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
        let html = fluidcraft_report::html::render(&build(Inputs { case: &case, case_path: None, part_size: None, run: Some(run("finished", Some(fine))), figures: vec![], lang: Lang::En, title: None, hidden_plots: vec![] }));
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
        let run = |state: &str, reason: Option<&str>| RunData { state: state.into(), reason: reason.map(String::from), samples: &[], ctx: None, wall_s: 0.0, device: "cpu".into(), stored: None, panels: None, residuals: &[] };
        let ended = |r: RunData| run_details(&case, &r, false).groups.iter().find(|g| g.title == "How the run ended").unwrap().rows[0].value.clone();
        assert_eq!(ended(run("stopped", Some("stopped by the user"))), "stopped by hand");
        assert_eq!(ended(run("failed", Some("the pressure diverged"))), "diverged or failed: the pressure diverged");
        assert_eq!(ended(run("finished", Some("Maximum steps reached"))), "stopping criterion: Maximum steps reached");
        let d = run_details(&case, &run("finished", None), false);
        let all: Vec<&str> = d.groups.iter().flat_map(|g| g.rows.iter()).map(|r| r.value.as_str()).collect();
        assert!(all.iter().filter(|v| **v == "not measured").count() >= 3, "{all:?}");
    }
}
