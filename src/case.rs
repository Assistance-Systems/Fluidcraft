//! A simulation case as a set of named objects, the way an engineering workbench keeps them:
//! meshes, the solver, stopping criteria, reports, monitor plots and scenes. The desktop app
//! shows each object as a node in its simulation tree, and the case file stores them, so a
//! lattice Boltzmann case set up in the app runs the same way from the command line (a
//! finite-volume case runs in Studio or through the MCP server).
//!
//! Objects that come in lists live in an [`ObjectList`], which keeps their names unique.
//! Other objects refer to them by name (a monitor plot names the reports it shows, an
//! asymptotic stopping criterion names the report it watches), so renaming goes through
//! [`Case::rename`], which updates those references.

use crate::solver::Collision;
use crate::tunnel::{Sample, TunnelOpts};
pub use fluidcraft_case::issue::{Fix, Issue as CaseIssue, NodePath, Severity};
use fluidcraft_case::left_out::Runner;
use fluidcraft_case::units::In;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::borrow::Cow;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

/// Case file format version written by [`Case::save`]. Version 1 files (only a `[tunnel]`
/// table) still load: the objects are then made from the tunnel settings.
pub const CASE_VERSION: u32 = 2;

pub use fluidcraft_case::objects::{Named, ObjectList};
pub use fluidcraft_case::plotstyle::PlotStyle;
pub use fluidcraft_case::setup::{AutoMeshControls, AxisDirection, MeshLength, MeshZone, Mesher, SurfaceControl, SurfaceLayers, WakeRefinement, ZoneShape};
pub use fluidcraft_case::units::{display_factor, display_units, in_unit, ShownAs};

macro_rules! named {
    ($($t:ty),*) => {$(
        impl Named for $t {
            fn name(&self) -> &str {
                &self.name
            }
            fn set_name(&mut self, name: String) {
                self.name = name;
            }
        }
    )*};
}


// ----------------------------------------------------------------------------------------
// Meshes

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MeshSpec {
    pub name: String,
    #[serde(flatten)]
    pub kind: MeshKind,
    /// The mesh made from these settings and kept with the case (Generate mesh, `mesh.make`);
    /// `None` until it is generated, or after Clear generated mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub generated: Option<MeshState>,
}

impl MeshSpec {
    /// A mesh object with nothing generated yet.
    pub fn new(name: impl Into<String>, kind: MeshKind) -> MeshSpec {
        MeshSpec { name: name.into(), kind, generated: None }
    }

    /// The failing checks of its generated mesh to look at before a run ([`MeshCheck::before_a_run`]).
    pub fn to_look_at(&self) -> Vec<&MeshCheck> {
        self.generated.as_ref().map_or(vec![], |g| MeshCheck::before_a_run(&g.quality, self.kind.is_automated()))
    }
}

/// A generated mesh kept with the case: what it was made from, its size and quality. The mesh
/// itself is stored next to the case file, in `<case name>.meshes/<inputs_hash>.fcmesh`, when
/// the case is saved (and right away when the case already has a file).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MeshState {
    /// Digest of everything the mesh was made from; the mesh is up to date while the settings,
    /// the part and the flow give the same digest.
    pub inputs_hash: String,
    /// The inputs one by one ("base size" = "0.25 m", "part geometry" = "#…"), so a changed
    /// one can be named.
    #[serde(default)]
    pub inputs: std::collections::BTreeMap<String, String>,
    pub cells: usize,
    pub faces: usize,
    pub points: usize,
    /// The quality checks of the mesh, each with its verdict.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub quality: Vec<MeshCheck>,
    /// What the mesher warned about.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
    /// When it was made, ms since 1970.
    pub made_at_ms: u64,
    /// How long making it took, s.
    #[serde(default)]
    pub seconds: f64,
    /// Where the mesh is stored when it is not in the case's own mesh folder (the copy of the
    /// case a job or a run works on names its absolute path).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub file: Option<PathBuf>,
}

/// One quality check of a generated mesh.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MeshCheck {
    /// Stable key, e.g. "max_non_orthogonality".
    pub field: String,
    pub label: String,
    pub value: f64,
    /// The value as shown, with its unit.
    pub text: String,
    /// Within what the solver handles well.
    pub ok: bool,
    /// What it is judged by, in words ("below 70°"); empty for a number that is only
    /// information, and in meshes kept before checks said so.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub limit: String,
}

impl MeshCheck {
    /// A failing check in words: "max non-orthogonality 78.1° (good: below 70°)".
    pub fn to_look_at(&self) -> String {
        let what = format!("{} {}", self.label.to_lowercase(), self.text);
        if self.limit.is_empty() {
            what
        } else {
            format!("{what} (good: {})", self.limit)
        }
    }

    /// Whether a run may stop or give a wrong answer where this check fails. The others tell how even a mesh is: they fail at
    /// edges and in the thin layers at the walls in the automated mesh of nearly every part, also in that of the long wing at
    /// 4.11° (Final), whose lift and drag come within 1 % of the measured ones (`fv-rectangular-wing`).
    pub fn hinders_a_run(&self) -> bool {
        const EVENNESS: [&str; 6] = ["max_skewness", "min_volume_change", "volume_jump_cells", "max_aspect_ratio", "last_layer", "severe_boundary_faces"];
        !EVENNESS.contains(&self.field.as_str())
    }

    /// The failing ones of `checks` to look at before a run. An `automated` mesh is FluidCraft's own work: only those that
    /// hinder a run count. Whoever made another mesh can even it out, so there all of them do.
    pub fn before_a_run(checks: &[MeshCheck], automated: bool) -> Vec<&MeshCheck> {
        checks.iter().filter(|c| !c.ok && (!automated || c.hinders_a_run())).collect()
    }

    /// What the failing checks of an automated mesh say where none of them hinders a run, each named with its limit in `past`.
    pub fn fit_to_run(past: &[String]) -> String {
        let n = if past.len() == 1 { "1 check is past its limit".to_string() } else { format!("{} checks are past their limits", past.len()) };
        format!("fit to run on. At edges and in the thin layers at the walls {n}, as on nearly every part: {}", past.join("; "))
    }
}

/// What a mesh is and how it is made.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum MeshKind {
    /// Uniform Cartesian lattice for the lattice Boltzmann solver, sized from the part.
    Lattice {
        /// Cells across the part's largest frontal dimension.
        cells: usize,
    },
    /// Polyhedral cell mesh for the finite-volume solver.
    Polyhedral {
        #[serde(flatten)]
        source: PolySource,
    },
}

/// Where a polyhedral mesh comes from.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "source", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum PolySource {
    /// Structured hexahedral block around the part's tunnel, with this many cells per axis.
    Block { cells: [usize; 3] },
    /// A mesh file (Gmsh `.msh` or an OpenFOAM `polyMesh` folder) whose coordinates are in
    /// `unit` (metres when left out); a 2D mesh is extruded one cell `thickness_2d` thick (m;
    /// [`THICKNESS_2D`] when left out). `surfaces` are the mesh's surfaces as it was last read
    /// (by `mesh.import` or Generate mesh), which boundaries may list.
    File {
        path: PathBuf,
        #[serde(default = "metres", skip_serializing_if = "is_metres")]
        unit: crate::parts::LengthUnit,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        thickness_2d: Option<f64>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        surfaces: Vec<MeshSurface>,
    },
    /// Hex-dominant octree mesh generated from the part surface: castellated, snapped, with
    /// prism layers. `base_size` (m) 0 lets FluidCraft choose it. `prism_layers` is their number:
    /// 0 (or left out) lets FluidCraft choose, and none is said with `controls.no_prism_layers`
    /// (in mesh.add, a `prism_layers` of 0 says none too). `zones` get cells of their own size;
    /// `controls` are the other sizes and the prism layers' shape.
    Automated {
        base_size: f64,
        #[serde(default)]
        prism_layers: usize,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        zones: Vec<MeshZone>,
        #[serde(default, skip_serializing_if = "AutoMeshControls::is_auto")]
        controls: AutoMeshControls,
    },
}

/// How thick a 2D mesh file is made when nothing else is set, m.
pub const THICKNESS_2D: f64 = 0.01;

/// What a 2D case is made of, [`Case::two_d`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TwoD {
    /// How thick the mesh is along Z, m.
    pub thickness: f64,
    /// How far the body reaches along X, m: the reference length of a 2D case.
    pub chord: Option<f64>,
}

/// A surface (patch) of a mesh read from a file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MeshSurface {
    pub name: String,
    /// Its type in the file: "patch", "wall", "symmetryPlane" or "empty" (the front and back of a 2D
    /// mesh, which need no boundary).
    #[serde(rename = "type")]
    pub kind: String,
    pub faces: usize,
    /// How far it reaches along X, lowest and highest, in the file's units (a 2D case takes the
    /// body's chord from it). Left out in a file kept before this was recorded.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub x_extent: Option<[f64; 2]>,
}

fn metres() -> crate::parts::LengthUnit {
    crate::parts::LengthUnit::M
}

fn is_metres(u: &crate::parts::LengthUnit) -> bool {
    *u == crate::parts::LengthUnit::M
}

impl PolySource {
    /// Mesh file `path` in metres, a 2D one made [`THICKNESS_2D`] thick.
    pub fn file(path: impl Into<PathBuf>) -> PolySource {
        PolySource::File { path: path.into(), unit: metres(), thickness_2d: None, surfaces: vec![] }
    }

    /// An automated mesh whose sizes FluidCraft chooses.
    pub fn automated() -> PolySource {
        PolySource::Automated { base_size: 0.0, prism_layers: 0, zones: vec![], controls: AutoMeshControls::default() }
    }
}

impl MeshKind {
    /// FluidCraft makes the mesh from the parts (or from a region's sea mesh plan).
    pub fn is_automated(&self) -> bool {
        matches!(self, MeshKind::Polyhedral { source: PolySource::Automated { .. } })
    }

    pub fn describe(&self) -> &'static str {
        match self {
            MeshKind::Lattice { .. } => "Lattice (LBM)",
            MeshKind::Polyhedral { source: PolySource::Block { .. } } => "Block mesh (FV)",
            MeshKind::Polyhedral { source: PolySource::File { .. } } => "Imported mesh (FV)",
            MeshKind::Polyhedral { source: PolySource::Automated { .. } } => "Automated mesh (FV)",
        }
    }

    pub fn default_name(&self) -> &'static str {
        match self {
            MeshKind::Lattice { .. } => "Lattice",
            MeshKind::Polyhedral { source: PolySource::Block { .. } } => "Block mesh",
            MeshKind::Polyhedral { source: PolySource::File { .. } } => "Imported mesh",
            MeshKind::Polyhedral { source: PolySource::Automated { .. } } => "Automated mesh",
        }
    }

    /// The solver method family this mesh can be used with.
    pub fn fits(&self, m: &SolverMethod) -> bool {
        matches!((self, m), (MeshKind::Lattice { .. }, SolverMethod::Lbm { .. }) | (MeshKind::Polyhedral { .. }, SolverMethod::FvRans { .. } | SolverMethod::FvDensity { .. }))
    }
}

named!(MeshSpec, StopCriterion, Report, Monitor, Scene);

// ----------------------------------------------------------------------------------------
// Solver

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolverSpec {
    /// Name of the mesh the solver runs on.
    pub mesh: String,
    #[serde(flatten)]
    pub method: SolverMethod,
    /// How the lattice Boltzmann collision model was chosen: automatically from the Reynolds
    /// number, or by you (then locked). Kept in step with `method` by
    /// [`crate::preflight::refresh_collision`]; `None` in files written before it existed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub collision_choice: Option<fluidcraft_case::Resolved<Collision>>,
    /// Single or double precision: automatic (single for lattice Boltzmann, double for finite
    /// volume) until you pick one, which locks it. Kept in step with `method` by
    /// [`crate::preflight::refresh_precision`]; `None` in files written before it existed, which
    /// reads as automatic. Solvers read it through [`SolverSpec::precision`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub precision: Option<fluidcraft_case::Resolved<Precision>>,
    /// Restart files ("Autosave"; STAR-CCM+: auto save, Fluent: autosave of data files): how
    /// often a run saves its whole state so it can be continued after a crash or for longer.
    /// `None` (also files written before it existed) is the default, every 15 minutes keeping
    /// two; read it through [`SolverSpec::autosave`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub autosave: Option<fluidcraft_case::restart::AutosaveSettings>,
    /// Saved states ("Solution history"; STAR-CCM+: auto save of simulation files): how often
    /// a run saves every zone and field so each moment can be opened later, also while the run
    /// goes. `None` (also files written before it existed) is the default, every 10 minutes of
    /// wall-clock time keeping the newest 10; read it through [`SolverSpec::save_fields`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub save_fields: Option<fluidcraft_case::results::SaveFieldsSettings>,
    /// The stopping criteria show every rule a run stops at (cases from 0.10 on). A case file
    /// written before has `false`: its finite-volume runs also followed rules that
    /// were not criteria, and opening it adds them ([`Case::show_hidden_criteria`]).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub criteria_shown: bool,
    /// How many steps Step runs (iterations of a steady run, time steps of a run in time; as
    /// STAR-CCM+'s Step): automatically one until you set it, which locks it. `None` (also
    /// files written before it existed) is one; read it through [`SolverSpec::step_size`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub step_size: Option<fluidcraft_case::Resolved<usize>>,
    /// The finite-volume solver's numerics you set (under-relaxation, mesh correction passes,
    /// the robust start); the others are automatic, the solver's own (`value.*` on
    /// solvers/solver).
    #[serde(default, skip_serializing_if = "fluidcraft_case::numerics::FvNumerics::is_auto")]
    pub numerics: fluidcraft_case::numerics::FvNumerics,
    /// The finite-volume solver's pressure linear solver ("Pressure solver"): automatic (DIC on
    /// small meshes, AMG from `amg.auto_min_cells` cells) until you pick one. Files written
    /// before it existed read as automatic.
    #[serde(default, skip_serializing_if = "is_auto_solver")]
    pub linear_solver: crate::linear_solver::LinearSolver,
    /// The AMG cycle and sweeps (defaults until you set them).
    #[serde(default, skip_serializing_if = "crate::linear_solver::AmgOptions::is_default")]
    pub amg: crate::linear_solver::AmgOptions,
}

fn is_auto_solver(s: &crate::linear_solver::LinearSolver) -> bool {
    *s == crate::linear_solver::LinearSolver::Auto
}

/// The step count Step runs when you set none: one step, as STAR-CCM+'s Step.
pub fn auto_step_size() -> fluidcraft_case::Resolved<usize> {
    fluidcraft_case::Resolved::auto(1, "solver.step_size", "Step runs one step (iteration or time step) at a time unless you set more, as STAR-CCM+'s Step", vec![])
}

impl Case {
    /// Why the run does not take the finite-volume numerics (Solver > Numerics), if it does
    /// not: they belong to the pressure-based solver of single-phase flow; the density-based,
    /// the free-surface and the two-fluid solvers keep their own.
    pub fn numerics_refused(&self) -> Option<&'static str> {
        if !matches!(self.solver.method, SolverMethod::FvRans { .. }) {
            return Some("the numerics belong to the pressure-based finite-volume solver; this case uses another solver");
        }
        let s = &self.setup;
        let phys = s.regions.get(0).and_then(|r| s.physics.by_name(&r.physics))?;
        if phys.free_surface() {
            return Some("the free-surface solver keeps its own numerics; these belong to runs of one fluid phase on the pressure-based finite-volume solver");
        }
        phys.eulerian
            .is_some()
            .then_some("the solver of the Eulerian multiphase model keeps its own numerics; these belong to runs of one fluid phase on the pressure-based finite-volume solver")
    }

    /// Why the pressure solver is not the case's to set, if it is not: the lattice Boltzmann and the density-based
    /// solvers have no pressure equation.
    pub fn linear_solver_refused(&self) -> Option<&'static str> {
        match self.solver.method {
            SolverMethod::Lbm { .. } => Some("the pressure solver belongs to the finite-volume solvers; the lattice Boltzmann solver has no pressure equation to solve"),
            SolverMethod::FvDensity { .. } if !self.setup.regions.get(0).and_then(|r| self.setup.physics.by_name(&r.physics)).is_some_and(|p| p.free_surface()) => {
                Some("the pressure solver belongs to the pressure-based finite-volume solver; the density-based solver has no pressure equation to solve")
            }
            _ => None,
        }
    }

    /// The solver a run of the case goes to, which its physics decides as well as its solver (`api/src/fv.rs` picks it the
    /// same way). None where the two do not go together, which has an error of its own.
    pub fn runner(&self) -> Option<Runner> {
        let r = self.setup.regions.get(0)?;
        let c = self.setup.physics.by_name(&r.physics)?;
        let density_based = matches!(self.solver.method, SolverMethod::FvDensity { .. });
        Some(match self.solver.method {
            SolverMethod::Lbm { .. } => return self.is_tunnel_region().then_some(Runner::Lattice),
            _ if c.eulerian.is_some() && density_based => return None,
            _ if c.eulerian.is_some() => Runner::TwoFluid,
            _ if c.free_surface() => Runner::FreeSurface,
            _ if density_based => Runner::DensityBased,
            _ if self.setup.gas(c).is_some() => Runner::Gas,
            _ => Runner::OneFluid,
        })
    }

    /// The solver in words, with what the case's physics makes of it: "Finite volume, transient, LES". The method alone
    /// ([`SolverMethod::describe`]) names RANS models only, and keeps the last one it had when the physics takes another kind.
    pub fn solver_in_words(&self) -> String {
        let s = &self.setup;
        let physics = s.regions.get(0).and_then(|r| s.physics.by_name(&r.physics)).or(s.physics.get(0));
        let words = match (&self.solver.method, physics) {
            (SolverMethod::FvRans { time, .. }, Some(p)) => finite_volume_words(*time, p.turbulence),
            (method, _) => method.describe(),
        };
        match self.runner() {
            Some(Runner::FreeSurface) => format!("{words}, free surface (VOF)"),
            Some(Runner::TwoFluid) => format!("{words}, two fluids (Eulerian)"),
            _ => words,
        }
    }

    /// Settings of the solver that the run leaves out: numerics and a pressure solver you set before the case went to
    /// another solver, and the limits of the inner iterations where the solver takes a number of its own.
    fn solver_settings_left_out(&self) -> Vec<CaseIssue> {
        let mut v = vec![];
        let solver = NodePath::from("solvers/solver");
        let kept = "They are kept for when the case goes back to a solver that takes them.";
        if let (Some(why), Some(set)) = (self.numerics_refused(), self.solver.numerics.describe(self.numerics_shape())) {
            v.push(CaseIssue::info(solver.clone(), format!("numerics you set are left out of the run ({set}): {why}")).rule("solver.numerics_left_out").hint(kept));
        }
        if let Some(why) = self.linear_solver_refused().filter(|_| !is_auto_solver(&self.solver.linear_solver)) {
            v.push(
                CaseIssue::info(solver, format!("the pressure solver you chose ({}) is left out of the run: {why}", self.solver.linear_solver.label()))
                    .rule("solver.pressure_solver_left_out")
                    .hint(kept),
            );
        }
        if let Some(runner @ (Runner::FreeSurface | Runner::TwoFluid | Runner::DensityBased)) = self.runner().filter(|_| self.solver.method.run_kind() == RunKind::Transient) {
            for c in self.stopping.iter().filter(|c| c.enabled) {
                // (every run in time is given the two with these limits)
                let yours = match c.kind {
                    StopKind::MaxInnerIterations { iterations } => iterations != MAX_INNER_ITERATIONS,
                    StopKind::InnerResiduals { below } => below != INNER_RESIDUAL_LIMIT,
                    _ => false,
                };
                if yours {
                    let text =
                        format!("\"{}\" ({}) is left out of the run: {} takes a number of iterations of its own in each time step", c.name, c.kind.describe(), runner.name());
                    v.push(CaseIssue::info(node_path(Kind::Stop, &c.name), text).rule("stopping.inner_iterations_left_out").fix(
                        "Disable it",
                        "stopping.enable",
                        json!({ "name": c.name, "enabled": false }),
                    ));
                }
            }
        }
        v
    }

    /// The children of the solver node in the tree: the parts of the run that have numerics
    /// (time stepping and flow, the turbulence with a RANS model, the energy with heat), none
    /// for a solver that keeps its own numerics.
    pub fn solver_parts(&self) -> Vec<fluidcraft_case::numerics::SolverPart> {
        if self.numerics_refused().is_some() {
            return vec![];
        }
        let shape = self.numerics_shape();
        fluidcraft_case::numerics::SolverPart::ALL.into_iter().filter(|p| p.active(shape)).collect()
    }

    /// What the finite-volume numerics' automatic values depend on: whether the run goes in
    /// time, whether its physics has a RANS model (DES runs one under it), and whether it
    /// transports heat or scalars.
    pub fn numerics_shape(&self) -> fluidcraft_case::numerics::RunShape {
        let s = &self.setup;
        let phys = s.regions.get(0).and_then(|r| s.physics.by_name(&r.physics)).or(s.physics.get(0));
        fluidcraft_case::numerics::RunShape {
            transient: self.solver.method.run_kind() == RunKind::Transient,
            turbulence: phys.is_some_and(|p| p.turbulence.is_rans() || p.turbulence == fluidcraft_case::setup::Turbulence::Des),
            heat: phys.is_some_and(|p| p.energy.is_some() || !p.scalars.is_empty() || p.species.is_some()),
        }
    }
}

impl SolverSpec {
    /// How many steps Step runs: the count you set, else one.
    pub fn step_size(&self) -> usize {
        self.step_size.as_ref().filter(|r| r.locked).map_or(1, |r| r.value.max(1))
    }

    /// How often runs save their fields: the case's setting, else every 10 minutes keeping 10.
    pub fn save_fields(&self) -> fluidcraft_case::results::SaveFieldsSettings {
        self.save_fields.unwrap_or_default()
    }

    /// How often runs save restart files: the case's setting, else every 15 minutes keeping two.
    pub fn autosave(&self) -> fluidcraft_case::restart::AutosaveSettings {
        self.autosave.unwrap_or_default()
    }

    /// The precision the solver computes in: the chosen one, else the automatic one.
    pub fn precision(&self) -> Precision {
        // an automatic value follows the solver even before it is refreshed
        match &self.precision {
            Some(r) if r.locked => r.value,
            _ => crate::preflight::auto_precision(&self.method).value,
        }
    }
}

/// How many digits a solver computes with ("Precision"; STAR-CCM+ and Fluent: mixed / single
/// or double precision). Single precision (32-bit numbers, about 7 digits) halves the lattice
/// Boltzmann solver's memory and runs faster; double precision (64-bit, about 16 digits) is for
/// very fine grids, tiny changes in large values and tight convergence. For the finite-volume
/// solver single means mixed precision: 32-bit linear solves, with residuals and the solution
/// kept in 64 bits, so it gives the double-precision answer faster but does not save memory.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Precision {
    #[default]
    Single,
    Double,
}

impl Precision {
    /// Plain name for the solver panel; the finite-volume solver's single precision is mixed.
    pub fn label(self, method: &SolverMethod) -> &'static str {
        match (self, method) {
            (Precision::Single, SolverMethod::FvRans { .. }) => "mixed (32-bit solves)",
            (Precision::Single, _) => "single (32-bit)",
            (Precision::Double, _) => "double (64-bit)",
        }
    }
}

impl std::fmt::Display for Precision {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Precision::Single => "single",
            Precision::Double => "double",
        })
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "method", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SolverMethod {
    /// Lattice Boltzmann on a uniform lattice: transient and incompressible (the lattice runs at
    /// Mach 0.09 whatever the speed).
    Lbm {
        collision: Collision,
        /// Run on the GPU when one is found.
        #[serde(default = "yes")]
        gpu: bool,
    },
    /// Pressure-based finite-volume RANS: k-ω SST, Spalart–Allmaras, realizable k-ε (two-layer),
    /// Wilcox k-ω or laminar; the wall treatment is the physics continuum's. The density is
    /// constant (incompressible flow, right up to about Mach 0.3), or an ideal gas
    /// (`equation_of_state`) from Mach 0 to about 0.8, with heat but no shock capturing.
    FvRans {
        #[serde(default)]
        time: TimeScheme,
        #[serde(default)]
        turbulence: RansModel,
    },
    /// Density-based finite volume for compressible flow ("Coupled flow" in STAR-CCM+): an
    /// ideal gas, steady or in time, with shocks captured by the flux. The physics' flow is inviscid (the
    /// Euler equations: walls slip, forces are pressure forces) or laminar (Navier–Stokes:
    /// walls hold the gas and take a temperature or a heat flux, forces add friction).
    FvDensity {
        #[serde(default)]
        flux: GasFlux,
        /// Steady: iterations with local time steps. Transient: time-accurate steps (explicit,
        /// sub-cycled at the stable time step).
        #[serde(default)]
        time: TimeScheme,
    },
}

/// The flux function of the density-based solver.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum GasFlux {
    /// HLLC (Toro): sharp shocks, contact surfaces and shear layers; it falls back to HLLE at
    /// strong shocks, which keeps bow shocks clean.
    #[default]
    Hllc,
    /// HLLE (Einfeldt): the most robust at strong shocks; smears contact surfaces and thermal
    /// boundary layers, which puts the wall heat flux of laminar flow too high.
    Hlle,
    /// AUSM+-up (Liou 2006): keeps the total temperature of a steady flow exactly.
    AusmPlusUp,
    /// Rusanov (local Lax–Friedrichs): the most dissipative; for a first look.
    Rusanov,
}

impl GasFlux {
    pub const ALL: [GasFlux; 4] = [GasFlux::Hllc, GasFlux::Hlle, GasFlux::AusmPlusUp, GasFlux::Rusanov];

    pub fn label(self) -> &'static str {
        match self {
            GasFlux::Hllc => "HLLC",
            GasFlux::Hlle => "HLLE",
            GasFlux::AusmPlusUp => "AUSM+-up",
            GasFlux::Rusanov => "Rusanov",
        }
    }
}

fn yes() -> bool {
    true
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum TimeScheme {
    /// SIMPLEC iterations to a steady state.
    #[default]
    Steady,
    /// PIMPLE time stepping.
    Transient,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RansModel {
    Laminar,
    /// Menter k-ω SST (2003).
    #[default]
    KOmegaSst,
    /// k-ω SST with Menter's γ transition model (2015).
    KOmegaSstGamma,
    /// k-ω SST with the γ-Re_θ transition model (Langtry & Menter 2009).
    KOmegaSstGammaReTheta,
    /// Spalart–Allmaras (one equation).
    SpalartAllmaras,
    /// Realizable k-ε with the two-layer near-wall treatment.
    RealizableKEpsilon,
    /// Standard k-ω (Wilcox 2006).
    KOmega,
    /// Standard k-ε (Launder & Spalding 1974) with the two-layer near-wall treatment.
    StandardKEpsilon,
    /// RNG k-ε (Yakhot et al. 1992) with the two-layer near-wall treatment.
    RngKEpsilon,
    /// The elliptic-blending k-ε model (Billard & Laurence 2012), resolved to the wall.
    EllipticBlendingKEpsilon,
    /// The explicit algebraic Reynolds stress model, k-ω (Hellsten 2005).
    KOmegaEarsm,
    /// The SSG/LRR-ω Reynolds stress transport model (Eisfeld et al. 2016), experimental.
    SsgLrrRsm,
}

impl RansModel {
    pub const ALL: [RansModel; 12] = [
        RansModel::KOmegaSst,
        RansModel::KOmegaSstGamma,
        RansModel::KOmegaSstGammaReTheta,
        RansModel::SpalartAllmaras,
        RansModel::RealizableKEpsilon,
        RansModel::StandardKEpsilon,
        RansModel::RngKEpsilon,
        RansModel::EllipticBlendingKEpsilon,
        RansModel::KOmega,
        RansModel::KOmegaEarsm,
        RansModel::SsgLrrRsm,
        RansModel::Laminar,
    ];

    /// The physics turbulence model this solver model runs.
    pub fn turbulence(self) -> fluidcraft_case::setup::Turbulence {
        use fluidcraft_case::setup::Turbulence as T;
        match self {
            RansModel::Laminar => T::Laminar,
            RansModel::KOmegaSst => T::KOmegaSst,
            RansModel::KOmegaSstGamma => T::KOmegaSstGamma,
            RansModel::KOmegaSstGammaReTheta => T::KOmegaSstGammaReTheta,
            RansModel::SpalartAllmaras => T::SpalartAllmaras,
            RansModel::RealizableKEpsilon => T::RealizableKEpsilon,
            RansModel::KOmega => T::KOmega,
            RansModel::StandardKEpsilon => T::StandardKEpsilon,
            RansModel::RngKEpsilon => T::RngKEpsilon,
            RansModel::EllipticBlendingKEpsilon => T::EllipticBlendingKEpsilon,
            RansModel::KOmegaEarsm => T::KOmegaEarsm,
            RansModel::SsgLrrRsm => T::SsgLrrRsm,
        }
    }

    /// The solver model for a physics turbulence model (None for LES, which RANS cannot run).
    pub fn of(t: fluidcraft_case::setup::Turbulence) -> Option<RansModel> {
        RansModel::ALL.into_iter().find(|m| m.turbulence() == t)
    }

    pub fn label(self) -> &'static str {
        self.turbulence().label()
    }
}

/// The pressure-based finite-volume solver in words: "Finite volume RANS, steady, k-ω SST", "Finite volume, transient, LES".
fn finite_volume_words(time: TimeScheme, t: fluidcraft_case::setup::Turbulence) -> String {
    use fluidcraft_case::setup::Turbulence;
    let time = if time == TimeScheme::Steady { "steady" } else { "transient" };
    let model = match t {
        Turbulence::Laminar => "laminar",
        Turbulence::Inviscid => "inviscid",
        t => t.label(),
    };
    format!("Finite volume{}, {time}, {model}", if t.is_rans() { " RANS" } else { "" })
}

/// The pressure-based finite-volume solver as `solver.set` takes it, without a turbulence model: the case's own then
/// stays, or FluidCraft picks one.
fn finite_volume(time: TimeScheme) -> serde_json::Value {
    json!({ "method": "fv_rans", "time": time })
}

impl SolverMethod {
    pub fn describe(&self) -> String {
        match self {
            SolverMethod::Lbm { collision: Collision::Trt, .. } => "Lattice Boltzmann, TRT (D3Q19)".into(),
            SolverMethod::Lbm { collision: Collision::Cumulant, .. } => "Lattice Boltzmann, cumulant (D3Q27)".into(),
            SolverMethod::FvRans { time, turbulence } => finite_volume_words(*time, turbulence.turbulence()),
            SolverMethod::FvDensity { flux, time } => format!("Finite volume, density-based (compressible), {}, {} flux", if *time == TimeScheme::Steady { "steady" } else { "transient" }, flux.label()),
        }
    }

    /// Whether this build can run the method.
    pub fn runnable(&self) -> bool {
        matches!(self, SolverMethod::Lbm { .. } | SolverMethod::FvRans { .. } | SolverMethod::FvDensity { .. })
    }

    /// The method as the case file names it, and the file of a run: "lbm", "fv_rans" or "fv_density".
    pub fn name(&self) -> &'static str {
        match self {
            SolverMethod::Lbm { .. } => "lbm",
            SolverMethod::FvRans { .. } => "fv_rans",
            SolverMethod::FvDensity { .. } => "fv_density",
        }
    }

    /// A finite-volume method (pressure-based or density-based), on a polyhedral mesh.
    pub fn is_fv(&self) -> bool {
        matches!(self, SolverMethod::FvRans { .. } | SolverMethod::FvDensity { .. })
    }

    /// What a run with this method advances by: lattice time steps, steady iterations or
    /// transient time steps.
    pub fn run_kind(&self) -> RunKind {
        match self {
            SolverMethod::Lbm { .. } => RunKind::Lattice,
            SolverMethod::FvRans { time: TimeScheme::Transient, .. } | SolverMethod::FvDensity { time: TimeScheme::Transient, .. } => RunKind::Transient,
            SolverMethod::FvRans { .. } | SolverMethod::FvDensity { .. } => RunKind::Steady,
        }
    }
}

// ----------------------------------------------------------------------------------------
// Reports

/// A quantity computed from the solution at every sample.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Report {
    pub name: String,
    /// The named surfaces a force or moment report is taken on, as `<part>/<surface>`; `*`
    /// stands for any run of characters, so `Wing/*` is every surface of the part `Wing`.
    /// Empty: the whole part. Both solvers give forces per surface of a part; point probes
    /// ignore it.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub surfaces: Vec<String>,
    /// The unit its values are shown, plotted and exported in, of the report's own kind: "kN"
    /// for a force, "kN m" for a moment, "bar" for a pressure, "km/h" for a speed. Its SI unit
    /// when absent. Values are kept in SI whatever it is.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub display_unit: Option<String>,
    /// Its values averaged over a window of samples (Fluent: Average Over): at each sample the
    /// mean of its own values over the window that ends there. None: its own values.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub average_over: Option<crate::reports::Window>,
    /// The folder ("group") it is drawn in under its tree folder; none: directly in the folder.
    /// Groups only organise the tree and never change a run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    /// Which part of the force a force, moment, coefficient or centre of pressure report takes
    /// on its surfaces: pressure, shear, or the total (the default). The finite-volume solvers
    /// split the force; the lattice solver gives the total only.
    #[serde(default, skip_serializing_if = "crate::reports::ForcePart::is_total")]
    pub part: crate::reports::ForcePart,
    /// One value for each surface it takes in, besides the total ("Drag force: Hull/Deck"):
    /// for force, moment, coefficient and centre of pressure reports and surface statistics.
    /// Finite-volume runs.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub per_surface: bool,
    #[serde(flatten)]
    pub kind: ReportKind,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ReportKind {
    /// Force on the part along `direction` (normalised), N.
    Force { direction: [f64; 3] },
    /// Force along `direction` over ½ ρ U² A. The reference area A is the part's frontal area
    /// along X unless `reference_area` sets it (a number in m², or `{"report": name}` for the
    /// value of a Frontal area report); U is the inlet speed and ρ the fluid's density unless
    /// `reference_speed` (m/s) or `reference_density` (kg/m³) set them.
    ForceCoefficient {
        direction: [f64; 3],
        #[serde(default, skip_serializing_if = "RefArea::is_auto")]
        reference_area: RefArea,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference_speed: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference_density: Option<f64>,
    },
    /// Moment of the force on the part about the line through `about` (m) along `axis`
    /// (normalised), N m; positive turns by the right-hand rule about `axis`.
    Moment { axis: [f64; 3], about: [f64; 3] },
    /// Moment over ½ ρ U² A L. A, U and ρ as for a force coefficient; L is the part's reference
    /// length (its larger extent along Y or Z) unless `reference_length` (m) sets it.
    MomentCoefficient {
        axis: [f64; 3],
        about: [f64; 3],
        #[serde(default, skip_serializing_if = "RefArea::is_auto")]
        reference_area: RefArea,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference_length: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference_speed: Option<f64>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference_density: Option<f64>,
    },
    /// The flow at a point (m) over time ("Point probe" report): velocity, a component of it,
    /// or pressure (`quantity`), or with `field` any field of the solution, a derived field or
    /// a field function ("Turbulent kinetic energy"), read as the post-processing reads a point
    /// probe. Probes with a `field` are sampled through the run's dynamic report columns, so a
    /// case can have as many as it likes (the run says when it has many). `at_part` names a point
    /// derived part the probe sits at: moving the part moves the probe (`at` is then ignored).
    Probe {
        #[serde(default)]
        at: [f64; 3],
        #[serde(default)]
        quantity: ProbeQuantity,
        #[serde(default, skip_serializing_if = "Option::is_none", deserialize_with = "crate::reports::opt_field_ref")]
        field: Option<fluidcraft_case::scene::FieldRef>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        at_part: Option<String>,
        /// The field's SI unit, as the fields of the case give it (filled in when the report
        /// is added or changed).
        #[serde(default, skip_serializing_if = "String::is_empty")]
        field_unit: String,
    },
    /// The area of the shadow the part (or the report's surfaces) casts along `normal`, m²
    /// ("Frontal area" report): the projected area, from the geometry, so it needs no run.
    /// Coefficients can take their reference area from it.
    FrontalArea { normal: [f64; 3] },
    /// The largest flow Courant number of the cells at each step ("Maximum Courant number"
    /// report): a run in time of the finite-volume solver; a steady run and the lattice give none.
    CourantMax,
    /// The mean flow Courant number of the cells at each step ("Mean Courant number" report), as above.
    CourantMean,
    /// A statistic of a field over boundaries and derived parts ("Surface statistic" report):
    /// its area average, mass flow average, integral, minimum, maximum, standard deviation or
    /// uniformity index, or the mass flow, volume flow or area of the faces
    /// ([`crate::reports::SurfaceStat`]). `parts` names boundaries (`Inlet`, or
    /// `<region>/<boundary>`), derived parts and mesh surfaces (`domain/x-`, `Part/*`).
    /// Finite-volume runs compute it at every sample.
    Surface {
        statistic: crate::reports::SurfaceStat,
        /// The field, by name or with a component; "Pressure" when left out. Mass flow, volume
        /// flow and area do not read it.
        #[serde(default = "crate::reports::pressure", deserialize_with = "crate::reports::field_ref")]
        field: fluidcraft_case::scene::FieldRef,
        parts: Vec<String>,
        /// The field's SI unit, as the fields of the case give it (filled in when the report
        /// is added or changed).
        #[serde(default, skip_serializing_if = "String::is_empty")]
        field_unit: String,
    },
    /// The drop in pressure from one set of boundaries to another, Pa ("Pressure drop"
    /// report): the average over `from` minus that over `to`, of the total or the static
    /// pressure, averaged by mass flow or by area. `from` and `to` name boundaries as a surface
    /// statistic's parts do; left out, `from` is the inlets and `to` the outlets.
    PressureDrop {
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        from: Vec<String>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        to: Vec<String>,
        #[serde(default)]
        pressure: crate::reports::PressureKind,
        #[serde(default)]
        weighting: crate::reports::Weighting,
    },
    /// A statistic of another report's values over a window of samples ("Statistic" report):
    /// their mean, minimum, maximum, standard deviation, RMS or sum over all samples, the last N,
    /// the last T seconds, or since a step or a time. At each sample it is the statistic of the
    /// window that ends there, so its plot is a running mean (or minimum, …) beside the report.
    Statistic {
        /// The report it is taken of, by name.
        of: String,
        statistic: crate::reports::SampleStat,
        #[serde(default)]
        window: crate::reports::Window,
        /// The SI unit of the report it is taken of (filled in when it is added).
        #[serde(default, skip_serializing_if = "String::is_empty")]
        unit: String,
    },
    /// The point on a plane where the moment of the force along `direction` vanishes ("Centre of
    /// pressure" report), its coordinate along `coordinate` (X unless the plane is across X, then
    /// Y), m: where the force acts, from the force and its moment about the origin
    /// ([`crate::reports::centre_of_pressure`]). On the whole part, or on named `surfaces`
    /// (finite-volume runs), pressure, shear or both (`part`).
    CentreOfPressure {
        direction: [f64; 3],
        #[serde(default)]
        plane: crate::reports::CopPlane,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        coordinate: Option<crate::reports::CopAxis>,
    },
    /// A statistic of a field over the cells of regions and derived parts ("Volume report"): its
    /// volume average, mass average, volume integral, mass integral, minimum, maximum, or the
    /// volume or mass of the cells ([`crate::reports::VolumeStat`]). `parts` names regions
    /// (whole, as the solution's zones: "Tunnel") and the derived parts box, sphere, cylinder and
    /// threshold, whose cells count. Finite-volume runs compute it at every sample.
    Volume {
        statistic: crate::reports::VolumeStat,
        /// The field, by name or with a component; "Pressure" when left out. Volume and mass do
        /// not read it.
        #[serde(default = "crate::reports::pressure", deserialize_with = "crate::reports::field_ref")]
        field: fluidcraft_case::scene::FieldRef,
        parts: Vec<String>,
        /// The field's SI unit (filled in when the report is added or changed).
        #[serde(default, skip_serializing_if = "String::is_empty")]
        field_unit: String,
    },
    /// What the run reports about itself ("System report"): the cell count, the wall-clock time
    /// of a step, the elapsed time, the memory, or the million cell updates per second.
    System { quantity: crate::reports::SystemQuantity },
    /// A value worked out at every sample from other reports and the parameters ("Expression
    /// report"): `${Drag force} / ${Lift force}`, `${Pressure drop} / (0.5 * rho * U_inf^2)`. The
    /// parameters' language: reports and parameters as `${Name}` (`$Name`, or bare when it is one
    /// word; a report wins over a parameter of the same name), numbers with units, + − × ÷ ^,
    /// functions, and `Time` (s; iterations on a steady run) and `Step`. Units are checked.
    Expression {
        expression: String,
        /// The SI unit of its values, from what it uses (filled in when it is added; one of the
        /// same kind given then becomes its display unit).
        #[serde(default, skip_serializing_if = "String::is_empty")]
        unit: String,
        /// The values of the parameters it uses, as the case had them when it was handed to a
        /// run or a table ([`Case::reports_with_parameters`]); empty in the case itself.
        #[serde(skip)]
        parameters: Vec<(String, fluidcraft_case::units::Quantity)>,
    },
}

/// Where a coefficient's reference area comes from. In a case file: left out (automatic), a
/// number (m²), or `{ report = "<name of a Frontal area report>" }`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RefArea {
    /// The part's frontal area along X, the same rule for every solver, or a 2D section's chord ×
    /// the mesh's thickness (null or left out).
    #[default]
    Auto,
    /// This area, m².
    Value(f64),
    /// The value of a Frontal area report of the case.
    Report { report: String },
}

impl RefArea {
    pub fn is_auto(&self) -> bool {
        *self == RefArea::Auto
    }

    /// Where the area comes from, in words: "frontal area along X", "set", "from report "X"".
    pub fn describe(&self) -> String {
        match self {
            RefArea::Auto => "frontal area along X".into(),
            RefArea::Value(_) => "set".into(),
            RefArea::Report { report } => format!("from report \"{report}\""),
        }
    }
}

/// What a probe report reads at its point.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ProbeQuantity {
    /// Speed, |u|, m/s.
    #[default]
    Speed,
    /// X component of the velocity, m/s.
    VelocityX,
    VelocityY,
    VelocityZ,
    /// Static pressure relative to the free stream, Pa.
    Pressure,
}

impl ProbeQuantity {
    pub const ALL: [ProbeQuantity; 5] = [ProbeQuantity::Speed, ProbeQuantity::VelocityX, ProbeQuantity::VelocityY, ProbeQuantity::VelocityZ, ProbeQuantity::Pressure];

    pub fn label(self) -> &'static str {
        match self {
            ProbeQuantity::Speed => "Velocity magnitude",
            ProbeQuantity::VelocityX => "Velocity X",
            ProbeQuantity::VelocityY => "Velocity Y",
            ProbeQuantity::VelocityZ => "Velocity Z",
            ProbeQuantity::Pressure => "Pressure",
        }
    }

    pub fn unit(self) -> &'static str {
        if self == ProbeQuantity::Pressure {
            "Pa"
        } else {
            "m/s"
        }
    }

    /// The field a probe of this quantity reads when it goes through the dynamic report columns.
    pub fn as_field(self) -> fluidcraft_case::scene::FieldRef {
        use fluidcraft_case::scene::{Component, FieldRef};
        match self {
            ProbeQuantity::Speed => FieldRef::new("Velocity"),
            ProbeQuantity::VelocityX => FieldRef::component("Velocity", Component::X),
            ProbeQuantity::VelocityY => FieldRef::component("Velocity", Component::Y),
            ProbeQuantity::VelocityZ => FieldRef::component("Velocity", Component::Z),
            ProbeQuantity::Pressure => FieldRef::new("Pressure"),
        }
    }

    /// The value from velocity `u` (m/s) and pressure `p` (Pa).
    pub fn of(self, u: [f64; 3], p: f64) -> f64 {
        match self {
            ProbeQuantity::Speed => (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt(),
            ProbeQuantity::VelocityX => u[0],
            ProbeQuantity::VelocityY => u[1],
            ProbeQuantity::VelocityZ => u[2],
            ProbeQuantity::Pressure => p,
        }
    }
}

/// A probe the solver reads every sample: a point and what to read there. Its [`ProbeSpec::key`]
/// finds its value among a sample's probe values, whatever the order of the reports.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProbeSpec {
    pub at: [f64; 3],
    pub quantity: ProbeQuantity,
}

impl ProbeSpec {
    pub fn key(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.at.map(key_bits).hash(&mut h);
        self.quantity.hash(&mut h);
        // 0 marks an empty slot
        h.finish().max(1)
    }
}

/// Point probes one sample can carry.
pub const MAX_PROBES: usize = 8;

/// The probes of `reports`, at most [`MAX_PROBES`], duplicates once.
pub fn probe_specs(reports: &ObjectList<Report>) -> Vec<ProbeSpec> {
    let mut v: Vec<ProbeSpec> = vec![];
    for r in reports.iter() {
        if let ReportKind::Probe { at, quantity, field: None, at_part: None, .. } = r.kind {
            let s = ProbeSpec { at, quantity };
            if v.len() < MAX_PROBES && !v.contains(&s) {
                v.push(s);
            }
        }
    }
    v
}

/// What the probes of `reports` with a field of their own read, each once. One on a point part reads where that is
/// ([`Case::reports_with_parameters`] says where).
pub fn field_probes(reports: &ObjectList<Report>) -> Vec<crate::tunnel::FieldProbe> {
    let mut v: Vec<crate::tunnel::FieldProbe> = vec![];
    for r in reports.iter() {
        if let (ReportKind::Probe { at, field: Some(field), .. }, Some(key)) = (&r.kind, r.solver_key()) {
            if v.iter().all(|p| p.key != key) {
                v.push(crate::tunnel::FieldProbe { key, at: *at, field: field.clone() });
            }
        }
    }
    v
}

/// The bits of `v` for a key, with −0 as 0: they compare equal, so they must hash alike.
fn key_bits(v: f64) -> u64 {
    if v == 0.0 {
        0
    } else {
        v.to_bits()
    }
}

/// Reports on named surfaces one sample can carry.
pub const MAX_SURFACE_REPORTS: usize = 8;

// whether a surface matches a pattern with `*` (shared with the automated mesh's surface controls)
pub use fluidcraft_case::setup::surface_matches;

/// A force or a moment, what a report on named surfaces measures.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LoadKind {
    /// The force along `direction`, N.
    Force { direction: [f64; 3] },
    /// The moment about the line through `about` along `axis`, N m.
    Moment { axis: [f64; 3], about: [f64; 3] },
}

/// What a report on named surfaces reads every sample: the solver's loads on the surfaces its
/// patterns match, as a force along a direction or a moment about an axis (coefficients divide
/// it). Its [`SurfaceLoadSpec::key`] finds its value among a sample's, whatever the order of the
/// reports.
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceLoadSpec {
    pub surfaces: Vec<String>,
    pub load: LoadKind,
}

/// [`SurfaceLoadSpec::key`] of the load `load` on `surfaces`, without making the spec.
fn load_key(surfaces: &[String], load: &LoadKind) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    surfaces.hash(&mut h);
    match *load {
        LoadKind::Force { direction } => (0u8, direction.map(key_bits)).hash(&mut h),
        LoadKind::Moment { axis, about } => (1u8, axis.map(key_bits), about.map(key_bits)).hash(&mut h),
    }
    // 0 marks an empty slot
    h.finish().max(1)
}

impl SurfaceLoadSpec {
    pub fn key(&self) -> u64 {
        load_key(&self.surfaces, &self.load)
    }

    /// Whether the report takes in surface `name`.
    pub fn covers(&self, name: &str) -> bool {
        self.surfaces.iter().any(|p| surface_matches(p, name))
    }

    /// The value from the solver's loads on each surface; None when none of them matches.
    pub fn value(&self, loads: &[fluidcraft_case::solver::SurfaceLoad]) -> Option<f64> {
        let (mut f, mut m, mut any) = ([0.0; 3], [0.0; 3], false);
        for l in loads.iter().filter(|l| self.covers(&l.surface)) {
            any = true;
            for a in 0..3 {
                f[a] += l.force[a];
                m[a] += l.moment[a];
            }
        }
        any.then(|| self.of_total(f, m))
    }

    /// The value from the total force `f` (N) on the surfaces the report takes in and its moment `m`
    /// (N m) about the origin.
    pub fn of_total(&self, f: [f64; 3], m: [f64; 3]) -> f64 {
        match self.load {
            LoadKind::Force { direction } => project(f, direction),
            LoadKind::Moment { axis, about } => moment_about(f, m, axis, about),
        }
    }
}

/// `reports` as a run evaluates them: coefficients take their reference areas from the values of
/// the reports that need no run, `statics` ([`Report::with_area_from`]).
pub fn reports_for_run(reports: &ObjectList<Report>, statics: &Statics) -> ObjectList<Report> {
    ObjectList(reports.iter().map(|r| r.with_area_from(statics)).collect())
}

/// The reports on named surfaces of `reports`, at most [`MAX_SURFACE_REPORTS`], each load
/// once (a force and its coefficient share one).
pub fn surface_load_specs(reports: &ObjectList<Report>) -> Vec<SurfaceLoadSpec> {
    let mut v = distinct_surface_loads(reports);
    v.truncate(MAX_SURFACE_REPORTS);
    v
}

/// Why reports on named surfaces will have no value, given the wall surfaces the solver gives loads on
/// (`None`: it gives no forces per surface): one line for each load no surface matches, naming its reports.
/// Empty when every report finds a surface.
pub fn surface_load_notes(reports: &ObjectList<Report>, surfaces: Option<&[String]>) -> Vec<String> {
    let specs = surface_load_specs(reports);
    let named = |pick: &dyn Fn(&SurfaceLoadSpec) -> bool| -> Vec<String> {
        reports.iter().filter(|r| r.surface_load().is_some_and(|l| specs.contains(&l) && pick(&l))).map(|r| format!("\"{}\"", r.name)).collect()
    };
    if specs.is_empty() {
        return vec![];
    }
    let Some(surfaces) = surfaces else {
        let n = named(&|_| true);
        return vec![format!("the reports on named surfaces ({}) have no value: this solver gives no forces per surface, only the force on the whole part", n.join(", "))];
    };
    if surfaces.is_empty() {
        let n = named(&|_| true);
        return vec![format!("the reports on named surfaces ({}) have no value: the mesh has no wall surfaces", n.join(", "))];
    }
    let shown: Vec<&str> = surfaces.iter().take(8).map(String::as_str).collect();
    let walls = format!("{}{}", shown.join(", "), if surfaces.len() > 8 { ", …" } else { "" });
    specs
        .iter()
        .filter(|s| !surfaces.iter().any(|w| s.covers(w)))
        .map(|s| {
            let n = named(&|l| l == s);
            format!("{} {} no value: no wall surface matches {} (the walls are {walls})", n.join(", "), if n.len() == 1 { "has" } else { "have" }, s.surfaces.join(", "))
        })
        .collect()
}

fn distinct_surface_loads(reports: &ObjectList<Report>) -> Vec<SurfaceLoadSpec> {
    let mut v: Vec<SurfaceLoadSpec> = vec![];
    for s in reports.iter().filter_map(Report::surface_load) {
        if !v.contains(&s) {
            v.push(s);
        }
    }
    v
}

/// What a report needs besides the force sample: the reference values coefficients take when
/// they do not set their own, and the values of reports that need no run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReportContext {
    /// Reference density, kg/m³: the fluid's.
    pub rho: f64,
    /// Reference speed, m/s: the inlet's.
    pub speed: f64,
    /// Reference area, m²: the part's frontal area along X ([`crate::reference`]); a 2D section's
    /// chord × the mesh's thickness.
    pub frontal_area: f64,
    /// The part's reference length (its larger extent along Y or Z), m; a 2D section's chord.
    pub length: f64,
    /// Whether the body is the section of a 2D case ([`Case::section`]), whose area and length
    /// follow a rule of their own.
    pub section: bool,
    /// Values of reports that need no run (Frontal area), by report name.
    pub statics: Statics,
    /// The temperature the flow starts at, K; None without heat ([`Case::start_temperature`]).
    pub start: Option<f64>,
}

/// Reports with a value from the geometry one context carries.
pub const MAX_STATIC_REPORTS: usize = 8;

/// Values of reports that need no run (Frontal area reports), by report name: at most
/// [`MAX_STATIC_REPORTS`], in fixed slots so a [`ReportContext`] stays a plain value.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Statics([(u64, f64); MAX_STATIC_REPORTS]);

fn name_key(name: &str) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    name.hash(&mut h);
    // 0 marks an empty slot
    h.finish().max(1)
}

impl Statics {
    /// The value of report `name`, if it is one of them.
    pub fn get(&self, name: &str) -> Option<f64> {
        let k = name_key(name);
        self.0.iter().find(|(key, _)| *key == k).map(|(_, v)| *v)
    }

    /// Set the value of report `name`; false when every slot is taken by others.
    pub fn set(&mut self, name: &str, value: f64) -> bool {
        let k = name_key(name);
        match self.0.iter_mut().find(|(key, _)| *key == k || *key == 0) {
            Some(slot) => {
                *slot = (k, value);
                true
            }
            None => false,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.0.iter().all(|(k, _)| *k == 0)
    }

    /// The values `values` gives, by report name (those past [`MAX_STATIC_REPORTS`] are left out).
    pub fn of<'a>(values: impl IntoIterator<Item = (&'a str, f64)>) -> Statics {
        let mut s = Statics::default();
        for (n, v) in values {
            s.set(n, v);
        }
        s
    }
}

impl ReportContext {
    /// A context without values of reports that need no run.
    pub fn new(rho: f64, speed: f64, frontal_area: f64, length: f64) -> ReportContext {
        ReportContext { rho, speed, frontal_area, length, section: false, statics: Statics::default(), start: None }
    }

    /// This context with its area and length said to be those of a 2D section, when `section`.
    pub fn of_section(self, section: bool) -> ReportContext {
        ReportContext { section, ..self }
    }

    /// What the automatic reference area is, in words.
    pub fn area_rule(&self) -> &'static str {
        if self.section {
            "chord × thickness"
        } else {
            "frontal area along X"
        }
    }

    /// What the automatic reference length is, in words.
    pub fn length_rule(&self) -> &'static str {
        if self.section {
            "chord"
        } else {
            "reference length (larger extent along Y or Z)"
        }
    }

    /// This context with the values of the reports that need no run, by name (see
    /// [`Report::needs_run`]).
    pub fn with_statics<'a>(mut self, values: impl IntoIterator<Item = (&'a str, f64)>) -> ReportContext {
        self.statics = Statics::of(values);
        self
    }

    /// This context for a flow that starts at `temperature` (K; None without heat).
    pub fn starting_at(self, temperature: Option<f64>) -> ReportContext {
        ReportContext { start: temperature, ..self }
    }
}

/// The reference values a coefficient report divides by, with where each came from.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ReferenceValues {
    /// m²
    pub area: f64,
    /// "frontal area along X" ("chord × thickness" for a 2D section), "set" or "from report "…"".
    pub area_from: String,
    /// m; moment coefficients only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub length: Option<f64>,
    /// "reference length (larger extent along Y or Z)" ("chord" for a 2D section) or "set".
    #[serde(skip_serializing_if = "Option::is_none")]
    pub length_from: Option<String>,
    /// m/s
    pub speed: f64,
    /// "inlet" or "set".
    pub speed_from: String,
    /// kg/m³
    pub density: f64,
    /// "fluid" or "set".
    pub density_from: String,
}

fn unit(d: [f64; 3]) -> [f64; 3] {
    let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    if l > 0.0 {
        d.map(|v| v / l)
    } else {
        [1.0, 0.0, 0.0]
    }
}

/// Force `f` along direction `d` (normalised).
fn project(f: [f64; 3], d: [f64; 3]) -> f64 {
    let d = unit(d);
    f[0] * d[0] + f[1] * d[1] + f[2] * d[2]
}

/// The moment about the line through `p` along `axis` (normalised) of force `f` whose moment
/// about the origin is `m`: M_p = M_0 − p × F, along the axis.
fn moment_about(f: [f64; 3], m: [f64; 3], axis: [f64; 3], p: [f64; 3]) -> f64 {
    let (d, r) = (unit(axis), [-p[0], -p[1], -p[2]]);
    let mp = [m[0] + r[1] * f[2] - r[2] * f[1], m[1] + r[2] * f[0] - r[0] * f[2], m[2] + r[0] * f[1] - r[1] * f[0]];
    mp[0] * d[0] + mp[1] * d[1] + mp[2] * d[2]
}

impl Case {
    /// The Courant number a fixed time step gives on the smallest cells of the generated mesh the
    /// solver uses, at the speed of the inflow, when it is high enough to look at (rule
    /// `dt.courant_high`: above 5, above 1 for an LES or a DES, which resolve the eddies). The thin
    /// cells along walls do not count, as they do not for the automatic time step, but in an LES,
    /// which resolves the eddies there too. A mesh kept by an older version only has its smallest
    /// volume, whose cube root then stands for the cell.
    pub fn courant_issue(&self) -> Option<CaseIssue> {
        if !matches!(self.solver.method, SolverMethod::FvRans { .. }) {
            return None;
        }
        let region = self.setup.regions.get(0)?;
        let p = self.setup.physics.by_name(&region.physics)?;
        let dt = p.time_step.value;
        if p.time != fluidcraft_case::setup::Time::Transient || !p.time_step.locked || dt <= 0.0 || p.time_step_varies() || p.free_surface() {
            return None;
        }
        let m = self.active_mesh().filter(|m| m.kind.fits(&self.solver.method))?;
        let kept = |field: &str| m.generated.as_ref().and_then(|g| g.quality.iter().find(|c| c.field == field)).map(|c| c.value);
        let all_count = p.turbulence == fluidcraft_case::setup::Turbulence::Les;
        let free = kept("free_cell_size").filter(|_| !all_count);
        let h = free.or_else(|| kept("min_volume").map(f64::cbrt)).filter(|h| *h > 0.0 && h.is_finite())?;
        let speed = self.inflow_speed().unwrap_or(self.tunnel.speed);
        let co = speed * dt / h;
        let limit = if p.turbulence.is_scale_resolving() { 1.0 } else { 5.0 };
        if co.is_nan() || co <= limit {
            return None;
        }
        let node = NodePath::new(&["physics", &p.name]);
        let (smallest, for_one) = (if dt < 1.0 { format!("{} ms", two_digits(dt * 1e3)) } else { format!("{} s", two_digits(dt)) }, two_digits(h / speed));
        let message = format!(
            "a time step of {smallest} gives a Courant number of about {} on the smallest cells of mesh \"{}\"{} ({} across, flow of {}): the solution may be inaccurate or diverge",
            two_digits(co),
            m.name,
            if free.is_some() { " away from walls" } else { "" },
            In(two_digits(h), "m"),
            In(two_digits(speed), "m/s")
        );
        Some(
            CaseIssue::warning(node.clone(), message)
                .rule("dt.courant_high")
                .fix("Use adaptive time steps", "value.set", json!({ "node": node, "field": "time_stepping", "value": "Adaptive (Courant)" }))
                .hint(format!("Or set the time step to {} s or less (Courant number 1 on those cells): value.set time_step.", for_one)),
        )
    }
}

impl Report {
    /// A report of any kind on the whole part.
    pub fn new(name: &str, kind: ReportKind) -> Report {
        Report { name: name.into(), surfaces: vec![], display_unit: None, average_over: None, group: None, part: Default::default(), per_surface: false, kind }
    }

    pub fn force(name: &str, direction: [f64; 3]) -> Report {
        Report::new(name, ReportKind::Force { direction })
    }

    pub fn coefficient(name: &str, direction: [f64; 3]) -> Report {
        Report::new(name, ReportKind::ForceCoefficient { direction, reference_area: RefArea::Auto, reference_speed: None, reference_density: None })
    }

    /// A moment coefficient about the line through `about` along `axis`, with automatic
    /// reference values.
    pub fn moment_coefficient(name: &str, axis: [f64; 3], about: [f64; 3]) -> Report {
        Report::new(name, ReportKind::MomentCoefficient { axis, about, reference_area: RefArea::Auto, reference_length: None, reference_speed: None, reference_density: None })
    }

    /// The projected area of the part (or of `surfaces`) along `normal`.
    pub fn frontal_area(name: &str, normal: [f64; 3]) -> Report {
        Report::new(name, ReportKind::FrontalArea { normal })
    }

    pub fn moment(name: &str, axis: [f64; 3], about: [f64; 3]) -> Report {
        Report::new(name, ReportKind::Moment { axis, about })
    }

    /// How hot the solid `solid` gets: the highest temperature of its cells.
    pub fn highest_temperature(solid: &str) -> Report {
        let field = fluidcraft_case::scene::FieldRef::new("Temperature");
        Report::new(
            &format!("Highest temperature of {solid}"),
            ReportKind::Volume { statistic: crate::reports::VolumeStat::Maximum, field, parts: vec![solid.into()], field_unit: "K".into() },
        )
    }

    /// What the solver computes for this report when it is on named surfaces; None on the
    /// whole part, and for point probes.
    pub fn surface_load(&self) -> Option<SurfaceLoadSpec> {
        self.load_kind().map(|load| SurfaceLoadSpec { surfaces: self.surfaces.clone(), load })
    }

    /// The force or moment of a report on named surfaces (see [`Report::surface_load`]); None
    /// for one the run computes with the finite-volume recorder ([`Report::raw_load_key`]).
    fn load_kind(&self) -> Option<LoadKind> {
        if self.surfaces.is_empty() || self.is_recorded() {
            return None;
        }
        self.load_of()
    }

    /// Whether it is the force on the whole part in some direction as it is at each step, or the
    /// coefficient of that.
    pub fn is_whole_force(&self) -> bool {
        let force = matches!(self.kind, ReportKind::Force { .. } | ReportKind::ForceCoefficient { .. });
        force && self.surfaces.is_empty() && self.part.is_total() && self.average_over.is_none()
    }

    /// The force or moment a force, moment or coefficient report is of, on named surfaces or not.
    pub fn load_kind_any(&self) -> Option<LoadKind> {
        self.load_of()
    }

    /// The force or moment a force, moment or coefficient report is of.
    fn load_of(&self) -> Option<LoadKind> {
        match self.kind {
            ReportKind::Force { direction } | ReportKind::ForceCoefficient { direction, .. } => Some(LoadKind::Force { direction }),
            ReportKind::Moment { axis, about } | ReportKind::MomentCoefficient { axis, about, .. } => Some(LoadKind::Moment { axis, about }),
            _ => None,
        }
    }

    /// Whether the finite-volume recorder computes this report's load, not the sample's: a
    /// pressure or shear force, or one with a value for each surface.
    fn is_recorded(&self) -> bool {
        (!self.part.is_total() || self.per_surface) && (self.load_of().is_some() || matches!(self.kind, ReportKind::CentreOfPressure { .. }))
    }

    /// The key a sample keeps the raw load (force in N or moment in N m) of a report the
    /// recorder computes under; coefficients share the load of the force they divide.
    pub fn raw_load_key(&self) -> Option<u64> {
        use std::hash::{Hash, Hasher};
        if !self.is_recorded() {
            return None;
        }
        let mut h = std::collections::hash_map::DefaultHasher::new();
        match self.load_of()? {
            LoadKind::Force { direction } => (3u8, direction.map(key_bits)).hash(&mut h),
            LoadKind::Moment { axis, about } => (4u8, axis.map(key_bits), about.map(key_bits)).hash(&mut h),
        }
        (&self.surfaces, self.part).hash(&mut h);
        Some(h.finish().max(1))
    }

    /// The axis a centre of pressure report gives the coordinate of.
    pub fn cop_coordinate(plane: crate::reports::CopPlane, coordinate: Option<crate::reports::CopAxis>) -> crate::reports::CopAxis {
        use crate::reports::CopAxis;
        coordinate.unwrap_or(if plane.axis == CopAxis::X { CopAxis::Y } else { CopAxis::X })
    }

    /// The key a sample keeps the value of a report computed on boundary faces, derived parts
    /// and the solver's surface loads under (Surface statistic, Pressure drop, probes of any
    /// field, volume reports, pressure and shear forces, forces on each surface, centres of
    /// pressure on named surfaces) or by the run (System report), from what it computes:
    /// reports that compute the same share it, whatever their names. None for other reports.
    pub fn solver_key(&self) -> Option<u64> {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        match &self.kind {
            ReportKind::Surface { statistic, field, parts, .. } => {
                (0u8, statistic, parts).hash(&mut h);
                if statistic.uses_field() {
                    (&field.name, field.component).hash(&mut h);
                }
            }
            ReportKind::PressureDrop { from, to, pressure, weighting } => (1u8, from, to, pressure, weighting).hash(&mut h),
            ReportKind::Probe { at, field: Some(field), at_part, .. } => {
                (2u8, at_part, (&field.name, field.component)).hash(&mut h);
                if at_part.is_none() {
                    at.map(key_bits).hash(&mut h);
                }
            }
            ReportKind::Volume { statistic, field, parts, .. } => {
                (5u8, statistic, parts).hash(&mut h);
                if statistic.uses_field() {
                    (&field.name, field.component).hash(&mut h);
                }
            }
            ReportKind::System { quantity } => (7u8, quantity).hash(&mut h),
            ReportKind::CentreOfPressure { direction, plane, coordinate } if self.is_recorded() || !self.surfaces.is_empty() => {
                let c = Report::cop_coordinate(*plane, *coordinate);
                (6u8, direction.map(key_bits), plane.axis, key_bits(plane.value), c, &self.surfaces, self.part).hash(&mut h);
            }
            _ => return self.raw_load_key(),
        }
        Some(h.finish().max(1))
    }

    /// What the run tells of itself (its time, its memory, its cells): no result of the flow, so
    /// there is nothing in it to settle.
    pub fn of_the_run(&self) -> bool {
        matches!(self.kind, ReportKind::System { .. })
    }

    /// Whether the report needs the finite-volume solver: the lattice gives no values on
    /// boundary faces and derived parts, no volume statistics, and only the total force. At a
    /// point it gives the fields `on_lattice` ([`crate::carried::Carries::at_points`]).
    pub fn needs_finite_volume(&self, on_lattice: &[String]) -> bool {
        let at_a_point = matches!(&self.kind, ReportKind::Probe { field: Some(f), .. } if on_lattice.contains(&f.name));
        self.solver_key().is_some() && !self.of_the_run() && !at_a_point
    }

    /// The load of this report from a sample: the recorder's, the sample's on named surfaces, or
    /// None on the whole part (worked out from the sample's force).
    fn sampled_load(&self, s: &Sample) -> Option<f64> {
        if let Some(k) = self.raw_load_key() {
            return Some(s.surface_stat(k));
        }
        self.load_kind().map(|l| s.load(load_key(&self.surfaces, &l)))
    }

    pub fn value(&self, s: &Sample, c: &ReportContext) -> f64 {
        // on named surfaces the solver gives the force or moment itself (NaN when it has none);
        // on the whole part it comes from the sample's force and its moment about the origin
        let on_surfaces = self.sampled_load(s);
        let proj = |d: [f64; 3]| on_surfaces.unwrap_or_else(|| project(s.force, d));
        let moment = |axis: [f64; 3], p: [f64; 3]| on_surfaces.unwrap_or_else(|| moment_about(s.force, s.moment, axis, p));
        let r = self.reference(c);
        let q = r.as_ref().map_or(f64::NAN, |r| 0.5 * r.density * r.speed * r.speed);
        match &self.kind {
            ReportKind::Force { direction } => proj(*direction),
            ReportKind::ForceCoefficient { direction, .. } => proj(*direction) / (q * r.map_or(f64::NAN, |r| r.area)),
            ReportKind::Moment { axis, about } => moment(*axis, *about),
            ReportKind::MomentCoefficient { axis, about, .. } => {
                let (a, l) = r.map_or((f64::NAN, f64::NAN), |r| (r.area, r.length.unwrap_or(f64::NAN)));
                moment(*axis, *about) / (q * a * l)
            }
            ReportKind::Probe { field: Some(_), .. } => self.solver_key().map_or(f64::NAN, |k| s.surface_stat(k)),
            ReportKind::Probe { at, quantity, .. } => {
                let v = s.probe(ProbeSpec { at: *at, quantity: *quantity }.key());
                // a probe past the eight the sample has slots for is read from the recorder
                if v.is_nan() {
                    let key = Report { kind: ReportKind::Probe { at: *at, quantity: *quantity, field: Some(quantity.as_field()), at_part: None, field_unit: String::new() }, ..Report::new("", ReportKind::FrontalArea { normal: [1.0, 0.0, 0.0] }) }.solver_key();
                    return key.map_or(f64::NAN, |k| s.surface_stat(k));
                }
                v
            }
            ReportKind::FrontalArea { .. } => c.statics.get(&self.name).unwrap_or(f64::NAN),
            ReportKind::CourantMax => s.courant[0],
            ReportKind::CourantMean => s.courant[1],
            ReportKind::Surface { .. } | ReportKind::PressureDrop { .. } | ReportKind::Volume { .. } | ReportKind::System { .. } => self.solver_key().map_or(f64::NAN, |k| s.surface_stat(k)),
            ReportKind::CentreOfPressure { direction, plane, coordinate } => match self.solver_key() {
                Some(k) => s.surface_stat(k),
                None => crate::reports::centre_of_pressure(s.force, s.moment, *direction, *plane, Report::cop_coordinate(*plane, *coordinate)),
            },
            // from the run's samples, not one: crate::reports::Series
            ReportKind::Statistic { .. } | ReportKind::Expression { .. } => f64::NAN,
        }
    }

    /// Whether its value at a sample depends on earlier samples (a statistic, a running average)
    /// or on other reports: its values come from [`crate::reports::Series`], not from
    /// [`Report::value`].
    pub fn needs_history(&self) -> bool {
        self.average_over.is_some() || matches!(self.kind, ReportKind::Statistic { .. } | ReportKind::Expression { .. })
    }

    /// Whether the report's value comes from the run's samples; false for one computed from the
    /// geometry (Frontal area), which has a value before any run.
    pub fn needs_run(&self) -> bool {
        !matches!(self.kind, ReportKind::FrontalArea { .. })
    }

    /// The reference values a coefficient divides by, as `c` and the report's own settings give
    /// them; None for other reports. An area taken from a report `c` has no value of is NaN.
    pub fn reference(&self, c: &ReportContext) -> Option<ReferenceValues> {
        let (area, length, speed, density) = match &self.kind {
            ReportKind::ForceCoefficient { reference_area, reference_speed, reference_density, .. } => (reference_area, None, reference_speed, reference_density),
            ReportKind::MomentCoefficient { reference_area, reference_length, reference_speed, reference_density, .. } => (reference_area, Some(reference_length), reference_speed, reference_density),
            _ => return None,
        };
        let set = |v: &Option<f64>, auto: f64, word: &str| v.map_or((auto, word.to_string()), |x| (x, "set".to_string()));
        let a = match area {
            RefArea::Auto => c.frontal_area,
            RefArea::Value(v) => *v,
            RefArea::Report { report } => c.statics.get(report).unwrap_or(f64::NAN),
        };
        let (speed, speed_from) = set(speed, c.speed, "inlet");
        let (density, density_from) = set(density, c.rho, "fluid");
        let (length, length_from) = match length {
            Some(l) => {
                let (v, w) = set(l, c.length, c.length_rule());
                (Some(v), Some(w))
            }
            None => (None, None),
        };
        let area_from = if area.is_auto() { c.area_rule().into() } else { area.describe() };
        Some(ReferenceValues { area: a, area_from, length, length_from, speed, speed_from, density, density_from })
    }

    /// The report whose value this coefficient takes its reference area from, if it does.
    pub fn area_report(&self) -> Option<&str> {
        match &self.kind {
            ReportKind::ForceCoefficient { reference_area: RefArea::Report { report }, .. } | ReportKind::MomentCoefficient { reference_area: RefArea::Report { report }, .. } => Some(report),
            _ => None,
        }
    }

    /// This report as a run evaluates it: a reference area taken from another report becomes
    /// that report's value in `statics`, so the run needs nothing else (unchanged without one).
    pub fn with_area_from(&self, statics: &Statics) -> Report {
        let mut r = self.clone();
        if let ReportKind::ForceCoefficient { reference_area, .. } | ReportKind::MomentCoefficient { reference_area, .. } = &mut r.kind {
            if let Some(v) = self.area_report().and_then(|n| statics.get(n)) {
                *reference_area = RefArea::Value(v);
            }
        }
        r
    }

    /// The SI unit its values are kept in ("" for a plain number, and for a statistic of a
    /// field whose unit is not known).
    pub fn unit(&self) -> std::borrow::Cow<'_, str> {
        match &self.kind {
            ReportKind::Force { .. } => "N".into(),
            ReportKind::Moment { .. } => "N m".into(),
            ReportKind::ForceCoefficient { .. } | ReportKind::MomentCoefficient { .. } | ReportKind::CourantMax | ReportKind::CourantMean => "".into(),
            ReportKind::Probe { field: Some(field), field_unit, .. } => (if field_unit.is_empty() { crate::reports::known_unit(&field.name).unwrap_or_default() } else { field_unit.as_str() }).into(),
            ReportKind::Probe { quantity, .. } => quantity.unit().into(),
            ReportKind::CentreOfPressure { .. } => "m".into(),
            ReportKind::Volume { statistic, field, field_unit, .. } => {
                let fu = if field_unit.is_empty() { crate::reports::known_unit(&field.name).unwrap_or_default() } else { field_unit.as_str() };
                statistic.unit(fu).into()
            }
            ReportKind::System { quantity } => quantity.unit().into(),
            ReportKind::FrontalArea { .. } => "m²".into(),
            ReportKind::Surface { statistic, field, field_unit, .. } => {
                let fu = if field_unit.is_empty() { crate::reports::known_unit(&field.name).unwrap_or_default() } else { field_unit.as_str() };
                statistic.unit(fu).into()
            }
            ReportKind::PressureDrop { .. } => "Pa".into(),
            ReportKind::Statistic { unit, .. } | ReportKind::Expression { unit, .. } => unit.as_str().into(),
        }
    }

    /// The boundaries and derived parts a Surface statistic or Pressure drop report is taken
    /// on, as it names them (a pressure drop's sides one after the other).
    pub fn parts(&self) -> Vec<&str> {
        match &self.kind {
            ReportKind::Surface { parts, .. } | ReportKind::Volume { parts, .. } => parts.iter().map(String::as_str).collect(),
            ReportKind::PressureDrop { from, to, .. } => from.iter().chain(to).map(String::as_str).collect(),
            ReportKind::Probe { at_part: Some(p), .. } => vec![p.as_str()],
            _ => vec![],
        }
    }

    /// The names of parts of a Surface statistic or Pressure drop report, mutably.
    fn parts_mut(&mut self) -> Vec<&mut String> {
        match &mut self.kind {
            ReportKind::Surface { parts, .. } | ReportKind::Volume { parts, .. } => parts.iter_mut().collect(),
            ReportKind::PressureDrop { from, to, .. } => from.iter_mut().chain(to.iter_mut()).collect(),
            ReportKind::Probe { at_part: Some(p), .. } => vec![p],
            _ => vec![],
        }
    }

    /// Its display unit's size in SI units (1000 for "kN"), or why its values cannot be shown
    /// in it; None when it has none.
    pub fn display_factor(&self) -> Option<Result<f64, String>> {
        let u = self.display_unit.as_deref().map(str::trim).filter(|u| !u.is_empty())?;
        Some(display_factor(&self.unit(), u).map_err(|e| format!("report \"{}\": {e}", self.name)))
    }

    /// The unit its values are shown in: its display unit, else the preferred unit for its kind
    /// ([`fluidcraft_case::units`]: Tools > Units), else its SI unit (also when its display unit
    /// does not fit).
    pub fn shown_unit(&self) -> String {
        match (self.display_factor(), self.display_unit.as_deref()) {
            (Some(Ok(_)), Some(u)) => u.trim().to_string(),
            (None, _) => fluidcraft_case::units::shown_in(&self.unit()).to_string(),
            _ => self.unit().to_string(),
        }
    }

    /// The size in SI units of [`Report::shown_unit`]: a value is shown as its SI value over
    /// it (1000 for kN; 1 in the SI unit).
    pub fn shown_factor(&self) -> f64 {
        match self.display_factor() {
            Some(Ok(f)) => f,
            Some(Err(_)) => 1.0,
            None => display_factor(&self.unit(), &self.shown_unit()).unwrap_or(1.0),
        }
    }

    /// Value `si` (in the report's SI unit) in [`Report::shown_unit`]. For many values, divide
    /// by [`Report::shown_factor`] once found.
    pub fn shown(&self, si: f64) -> f64 {
        si / self.shown_factor()
    }

    /// Its display unit, unless that is empty.
    fn own_unit(&self) -> Option<&str> {
        self.display_unit.as_deref().map(str::trim).filter(|u| !u.is_empty())
    }
}

/// How the values of `r`, one of `reports`, are shown: in its display unit, else in the preferred
/// unit for its kind ([`fluidcraft_case::units`]: Settings > Units), else in its SI unit; in that one
/// too when the unit asked for cannot show them ([`display_problem`]).
pub fn shown_as(reports: &ObjectList<Report>, r: &Report) -> ShownAs {
    let own = r.unit();
    values_in(reports, r, r.own_unit().unwrap_or_else(|| fluidcraft_case::units::shown_in(&own)))
}

/// The values of `r`, one of `reports`, in `unit`; in its own where that cannot show them.
pub fn values_in(reports: &ObjectList<Report>, r: &Report, unit: &str) -> ShownAs {
    in_unit(&r.unit(), crate::reports::gives_temperatures(&reports.0, r), unit).unwrap_or_else(|_| ShownAs::own(&r.unit()))
}

/// Why the values of `r`, one of `reports`, cannot be shown in its display unit; None when they can,
/// or when it has none.
pub fn display_problem(reports: &ObjectList<Report>, r: &Report) -> Option<String> {
    in_unit(&r.unit(), crate::reports::gives_temperatures(&reports.0, r), r.own_unit()?).err().map(|e| format!("report \"{}\": {e}", r.name))
}

/// Name of an axis-aligned direction, if it is one.
pub fn axis_name(d: [f64; 3]) -> Option<&'static str> {
    let names = [([1.0, 0.0, 0.0], "+X"), ([-1.0, 0.0, 0.0], "−X"), ([0.0, 1.0, 0.0], "+Y"), ([0.0, -1.0, 0.0], "−Y"), ([0.0, 0.0, 1.0], "+Z"), ([0.0, 0.0, -1.0], "−Z")];
    let u = unit(d);
    names.iter().find(|(a, _)| (0..3).all(|k| (a[k] - u[k]).abs() < 1e-12)).map(|(_, n)| *n)
}

// ----------------------------------------------------------------------------------------
// Stopping criteria

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct StopCriterion {
    /// Empty when adding one: it then takes the name of its kind ("Residual limit", …).
    #[serde(default)]
    pub name: String,
    #[serde(default = "yes")]
    pub enabled: bool,
    /// `Or`: this criterion alone stops the run. `And`: the run stops when every enabled
    /// `And` criterion is met at the same time.
    #[serde(default)]
    pub logic: Logic,
    /// The folder ("group") it is drawn in under its tree folder; none: directly in the folder.
    /// Groups only organise the tree and never change a run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    #[serde(flatten)]
    pub kind: StopKind,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Logic {
    #[default]
    Or,
    And,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum StopKind {
    /// Simulated time, s.
    PhysicalTime { seconds: f64 },
    /// Number of times the free stream crosses the domain.
    FlowThroughs { passes: f64 },
    /// Time steps (LBM) or iterations (steady FV).
    Steps { steps: usize },
    /// Wall-clock time of the run, s.
    WallTime { seconds: f64 },
    /// Every residual the solver reports has dropped below `below`, or those of `equations`
    /// (named as the residual plot names them: "continuity", "Ux", "p", "k", "omega", …).
    /// Steady runs; a transient run's time steps end at their inner-iteration criteria.
    Residual {
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        equations: Vec<String>,
        below: f64,
    },
    /// A report has settled: over the last `window` (seconds of simulated time, or iterations
    /// with `basis` iterations) it varied by at most `tolerance` (relative to its mean when
    /// `relative`). Added with `window` or `tolerance` left out (0), they are the run's
    /// defaults ([`converged_default`]). For the force on the whole part in a steady run (the drag or
    /// its coefficient) the rest of that force stands still too: the lift and the side force each
    /// vary by at most 4 times the tolerance, as a share of the whole force.
    Asymptotic {
        report: String,
        #[serde(default)]
        window: f64,
        #[serde(default)]
        tolerance: f64,
        #[serde(default)]
        relative: bool,
        /// Not checked before this simulated time (s) or iteration, so the start-up transient
        /// cannot trigger it.
        #[serde(default)]
        start: f64,
        /// What `window` and `start` count: simulated time (the default) or iterations, which a
        /// steady run counts.
        #[serde(default, skip_serializing_if = "Basis::is_time")]
        basis: Basis,
    },
    /// A report has passed a value: it is below `value`, or above it with `above` (STAR-CCM+'s
    /// Minimum and Maximum monitor criteria). Not checked before `start` (simulated time, or
    /// iterations with `basis` iterations), so the start-up transient cannot trigger it.
    ReportLimit {
        report: String,
        value: f64,
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        above: bool,
        #[serde(default)]
        start: f64,
        #[serde(default, skip_serializing_if = "Basis::is_time")]
        basis: Basis,
    },
    /// The standard deviation of a report over its last `samples` samples is at most `below`
    /// (a fraction of the mean's magnitude when `relative`): STAR-CCM+'s Standard Deviation
    /// criterion. Not checked before `start`.
    StandardDeviation {
        report: String,
        samples: usize,
        below: f64,
        #[serde(default)]
        relative: bool,
        #[serde(default)]
        start: f64,
        #[serde(default, skip_serializing_if = "Basis::is_time")]
        basis: Basis,
    },
    /// The report changes by at most `below` of its value from each sample to the next, over
    /// its last `samples` samples (Fluent's convergence conditions). Not checked before `start`.
    RelativeChange {
        report: String,
        samples: usize,
        below: f64,
        #[serde(default)]
        start: f64,
        #[serde(default, skip_serializing_if = "Basis::is_time")]
        basis: Basis,
    },
    /// The most inner iterations a time step of a finite-volume run in time takes ("Maximum
    /// inner iterations"): after them the run goes on to the next time step, whatever the
    /// residuals. It ends time steps, not the run.
    MaxInnerIterations { iterations: usize },
    /// A time step's inner iterations end once the residuals of its equations (momentum,
    /// pressure and the transported variables; not continuity) are below `below` ("Inner
    /// residuals below"), before the maximum. It ends time steps, not the run. A free-surface
    /// run takes one inner iteration a step unless a body moves.
    InnerResiduals { below: f64 },
}

/// What the window of a convergence criterion counts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Basis {
    /// Seconds of simulated time.
    #[default]
    Time,
    /// Iterations (steps) of the run, what a steady run counts.
    Iterations,
}

impl Basis {
    fn is_time(&self) -> bool {
        *self == Basis::Time
    }

    /// "s" or "iterations", after a window's number.
    pub fn unit(self) -> &'static str {
        match self {
            Basis::Time => "s",
            Basis::Iterations => "iterations",
        }
    }

    /// Where a sample is on this basis: its time (s) or its step.
    pub fn of(self, s: &Sample) -> f64 {
        match self {
            Basis::Time => s.time,
            Basis::Iterations => s.step as f64,
        }
    }
}

/// The convergence criterion on `report` FluidCraft suggests for a run of `kind`, the one
/// default the tree, the advice and the commands share: a steady run's report settles within
/// 0.2 % over 100 iterations, judged from iteration 200; a report of a run in time within 1 %
/// over half a flow-through (`pass_time`, s), judged from the end of the first one (0.5 s and
/// 1 s when the flow-through time is not known).
pub fn converged_default(report: &str, kind: RunKind, pass_time: Option<f64>) -> StopKind {
    if kind == RunKind::Steady {
        return StopKind::Asymptotic { report: report.into(), window: 100.0, tolerance: 0.002, relative: true, start: 200.0, basis: Basis::Iterations };
    }
    let (window, start) = pass_time.filter(|p| p.is_finite() && *p > 0.0).map_or((0.5, 1.0), |p| (two_digits(0.5 * p), two_digits(p)));
    StopKind::Asymptotic { report: report.into(), window, tolerance: 0.01, relative: true, start, basis: Basis::Time }
}

/// How many times what a criterion lets the drag of a steady run move the lift and the side force may move, as a
/// share of the whole force ([`StopKind::Asymptotic`]). While they are on their way the flow is, and it takes the
/// drag along in the end, however still that stands for now: the drag coefficient of a car with a steep rear stood at
/// 0.43 for 100 iterations, with the lift falling by 7 % of the force meanwhile, and went on to between 0.33 and 0.38. A
/// side force that sways a little in the wake holds nothing up.
pub const REST_OF_THE_FORCE: f64 = 4.0;

/// [`REST_OF_THE_FORCE`] for a lift or a side force that keeps rising or falling instead of swaying. The advice on a
/// finished run counts such a load from 1 % of the largest one, so a run at Standard that ends by its criterion is not sent
/// on by the advice: the lift of a car still fell by 1.7 % of the force when its drag had settled, and the box said "Settled"
/// with "Run 200 more iterations" under it.
pub const REST_ON_ITS_WAY: f64 = 2.0;

/// What a criterion that lets the drag of a steady run move by `tolerance` lets the rest of the force move by, in words:
/// "2 % (1 % while it keeps rising or falling)".
pub fn rest_stands(tolerance: f64) -> String {
    let percent = |times: f64| (times * tolerance * 1e6).round() / 1e4;
    format!("{} % ({} % while it keeps rising or falling)", percent(REST_OF_THE_FORCE), percent(REST_ON_ITS_WAY))
}

/// How far the force on the parts goes over `samples` along the axis (0 to 2) it moves most along, as a share of its
/// mean size there; none where there is no force.
fn force_moves(samples: &[Sample]) -> Option<(usize, f64)> {
    let along = |i: usize| samples.iter().map(move |s| s.force[i]);
    let size = (0..3).map(|i| (along(i).sum::<f64>() / samples.len() as f64).powi(2)).sum::<f64>().sqrt();
    let moves = |i: usize| (along(i).fold(f64::NEG_INFINITY, f64::max) - along(i).fold(f64::INFINITY, f64::min)) / size;
    (0..3).map(|i| (i, moves(i))).filter(|m| m.1.is_finite()).max_by(|a, b| a.1.total_cmp(&b.1))
}

/// Whether the force on the parts keeps rising or falling over `samples` along some axis, by more than `most` of what it is
/// along the axis it is largest on: the straight line through them covers half of the way from its lowest to its highest,
/// or more.
fn on_its_way(samples: &[Sample], most: f64) -> bool {
    let n = samples.len() as f64;
    let mean = |i: usize| samples.iter().map(|s| s.force[i]).sum::<f64>() / n;
    let largest = (0..3).map(|i| mean(i).abs()).fold(0.0, f64::max);
    (0..3).any(|i| {
        let (lo, hi) = samples.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), s| (a.min(s.force[i]), b.max(s.force[i])));
        let about_the_middle: f64 = samples.iter().enumerate().map(|(k, s)| (k as f64 - 0.5 * (n - 1.0)) * s.force[i]).sum();
        // the slope of the line of least squares, times the way from the first sample to the last
        let line = 12.0 * about_the_middle.abs() / (n * (n + 1.0));
        hi - lo > most * largest && line >= 0.5 * (hi - lo)
    })
}

/// `v` rounded to two significant digits.
fn two_digits(v: f64) -> f64 {
    let p = v.abs().log10().floor() as i32 - 1;
    times_ten_to((v * ten_to(-p)).round(), p)
}

/// `v` (> 0) rounded up to two significant digits (a hair above them stays: 0.0100000001 is
/// 0.010).
fn two_digits_up(v: f64) -> f64 {
    let p = v.log10().floor() as i32 - 1;
    times_ten_to((v * ten_to(-p) - 1e-9).ceil(), p)
}

fn ten_to(p: i32) -> f64 {
    10f64.powi(p)
}

/// `k` × 10^`p` as near as a float gets: 12 × 10⁻³ is 0.012, not 0.012000000000000002.
fn times_ten_to(k: f64, p: i32) -> f64 {
    if p < 0 {
        k / ten_to(-p)
    } else {
        k * ten_to(p)
    }
}

/// A count of samples: whole, or with one decimal below ten.
fn fmt_count(n: f64) -> String {
    if (n - n.round()).abs() < 1e-9 || n >= 10.0 {
        format!("{}", n.round())
    } else {
        format!("{n:.1}")
    }
}

/// One flow-through of a finite-volume run in time, s: the length of the domain made around a
/// part of `size` (m along X, Y, Z), about seven times its largest size across the flow plus
/// its length along X, over the inflow `speed` (m/s).
pub fn fv_flow_through_time(size: [f64; 3], speed: f64) -> f64 {
    (7.0 * size[1].max(size[2]) + size[0]) / speed.max(1e-9)
}

/// Fewest samples a convergence criterion's window should hold; with fewer it compares a few
/// samples only and may stop the run as soon as two of them agree.
pub const MIN_WINDOW_SAMPLES: f64 = 10.0;

/// ", from 200 iterations" after a criterion's description; nothing from the start.
fn from(start: f64, basis: Basis) -> String {
    if start > 0.0 {
        format!(", from {start} {}", basis.unit())
    } else {
        String::new()
    }
}

/// The report criteria beside "report converged" ([`StopKind::ReportLimit`],
/// [`StopKind::StandardDeviation`], [`StopKind::RelativeChange`]) as FluidCraft suggests them for
/// `report` on a run of `kind`: checked from where the convergence criterion is
/// ([`converged_default`]); a limit at 0 to set, a standard deviation of 0.1 % of the mean over
/// 100 samples, a relative change of 0.01 % over 10 samples.
pub fn report_criterion(which: &str, report: &str, kind: RunKind, pass_time: Option<f64>) -> Option<StopKind> {
    let StopKind::Asymptotic { start, basis, .. } = converged_default(report, kind, pass_time) else { return None };
    let report = report.to_string();
    Some(match which {
        "report_limit" => StopKind::ReportLimit { report, value: 0.0, above: false, start, basis },
        "standard_deviation" => StopKind::StandardDeviation { report, samples: 100, below: 0.001, relative: true, start, basis },
        "relative_change" => StopKind::RelativeChange { report, samples: 10, below: 1e-4, start, basis },
        _ => return None,
    })
}

impl StopKind {
    pub fn default_name(&self) -> String {
        match self {
            StopKind::PhysicalTime { .. } => "Physical time".into(),
            StopKind::FlowThroughs { .. } => "Flow-throughs".into(),
            StopKind::Steps { .. } => "Maximum steps".into(),
            StopKind::WallTime { .. } => "Wall-clock time".into(),
            StopKind::Residual { .. } => "Residual limit".into(),
            StopKind::Asymptotic { report, .. } => format!("{report} converged"),
            StopKind::ReportLimit { report, above, .. } => format!("{report} {}", if *above { "above" } else { "below" }),
            StopKind::StandardDeviation { report, .. } => format!("{report} standard deviation"),
            StopKind::RelativeChange { report, .. } => format!("{report} relative change"),
            StopKind::MaxInnerIterations { .. } => "Maximum inner iterations".into(),
            StopKind::InnerResiduals { .. } => "Inner residuals below".into(),
        }
    }

    pub fn describe(&self) -> String {
        match self {
            StopKind::PhysicalTime { seconds } => format!("simulated time ≥ {seconds} s"),
            StopKind::FlowThroughs { passes } => format!("{passes} flow-throughs"),
            StopKind::Steps { steps } => format!("{steps} steps"),
            StopKind::WallTime { seconds } => format!("run time ≥ {}", fmt_seconds(*seconds)),
            StopKind::Residual { equations, below } if equations.is_empty() => format!("every residual below {below:e}"),
            StopKind::Residual { equations, below } => format!("residuals of {} below {below:e}", equations.join(", ")),
            StopKind::Asymptotic { report, window, tolerance, relative, basis, .. } => {
                format!("{report} varies ≤ {tolerance}{} over {window} {}", if *relative { " (relative)" } else { "" }, basis.unit())
            }
            StopKind::ReportLimit { report, value, above, start, basis } => {
                format!("{report} {} {value}{}", if *above { "above" } else { "below" }, from(*start, *basis))
            }
            StopKind::StandardDeviation { report, samples, below, relative, start, basis } => {
                format!("{report}'s standard deviation over its last {samples} samples ≤ {below}{}{}", if *relative { " of its mean" } else { "" }, from(*start, *basis))
            }
            StopKind::RelativeChange { report, samples, below, start, basis } => {
                format!("{report} changes by ≤ {below} of its value from sample to sample over its last {samples}{}", from(*start, *basis))
            }
            StopKind::MaxInnerIterations { iterations } => format!("at most {iterations} inner iterations a time step"),
            StopKind::InnerResiduals { below } => format!("a time step's inner iterations end when its residuals are below {below:e}"),
        }
    }

    /// [`StopKind::describe`] for a run of `kind`: the steps of a steady run are iterations.
    pub fn describe_for(&self, kind: RunKind) -> String {
        match self {
            StopKind::Steps { steps } if kind == RunKind::Steady => format!("{steps} iterations"),
            _ => self.describe(),
        }
    }

    /// The report a criterion watches, if it watches one.
    pub fn report(&self) -> Option<&str> {
        match self {
            StopKind::Asymptotic { report, .. } | StopKind::ReportLimit { report, .. } | StopKind::StandardDeviation { report, .. } | StopKind::RelativeChange { report, .. } => Some(report),
            _ => None,
        }
    }

    /// The report a criterion watches, to rename it.
    pub fn report_mut(&mut self) -> Option<&mut String> {
        match self {
            StopKind::Asymptotic { report, .. } | StopKind::ReportLimit { report, .. } | StopKind::StandardDeviation { report, .. } | StopKind::RelativeChange { report, .. } => Some(report),
            _ => None,
        }
    }

    /// Whether meeting this criterion ends the run; the inner-iteration criteria end the time
    /// steps of a finite-volume run in time instead.
    pub fn ends_run(&self) -> bool {
        !matches!(self, StopKind::MaxInnerIterations { .. } | StopKind::InnerResiduals { .. })
    }
}

impl StopKind {
    /// A convergence criterion added with its window or tolerance left out (0) gets the run's
    /// defaults ([`converged_default`]); the report, and what was given, stay.
    pub fn with_defaults(self, kind: RunKind, pass_time: Option<f64>) -> StopKind {
        match self {
            StopKind::Asymptotic { report, window, tolerance, relative, start, basis } if window <= 0.0 || tolerance <= 0.0 => {
                let StopKind::Asymptotic { window: w, tolerance: t, relative: r, start: s, basis: b, .. } = converged_default(&report, kind, pass_time) else {
                    unreachable!("a convergence criterion")
                };
                let (window, start, basis) = if window <= 0.0 { (w, s, b) } else { (window, start, basis) };
                let (tolerance, relative) = if tolerance <= 0.0 { (t, r) } else { (tolerance, relative) };
                StopKind::Asymptotic { report, window, tolerance, relative, start, basis }
            }
            k => k,
        }
    }

    /// Whether a run of `kind` checks this criterion. Steady runs count iterations, not time,
    /// so a physical-time or flow-through limit does not apply to them; a residual limit
    /// applies to steady runs only.
    pub fn applies_to(&self, kind: RunKind) -> bool {
        match self {
            StopKind::PhysicalTime { .. } | StopKind::FlowThroughs { .. } => kind != RunKind::Steady,
            StopKind::Residual { .. } => kind == RunKind::Steady,
            StopKind::MaxInnerIterations { .. } | StopKind::InnerResiduals { .. } => kind == RunKind::Transient,
            StopKind::Steps { .. } | StopKind::WallTime { .. } | StopKind::Asymptotic { .. } => true,
            StopKind::ReportLimit { .. } | StopKind::StandardDeviation { .. } | StopKind::RelativeChange { .. } => true,
        }
    }

    /// Why a run of `kind` does not check this criterion, for the case check and the tree.
    pub fn not_applicable(&self, kind: RunKind) -> Option<&'static str> {
        if self.applies_to(kind) {
            return None;
        }
        Some(match self {
            StopKind::Residual { .. } => "residual limits are for steady runs; a transient run's time steps end at their inner iterations",
            StopKind::MaxInnerIterations { .. } | StopKind::InnerResiduals { .. } if kind == RunKind::Lattice => "the lattice Boltzmann solver takes no inner iterations",
            StopKind::MaxInnerIterations { .. } | StopKind::InnerResiduals { .. } => "inner iterations are for finite-volume runs in time: each iteration of a steady run is one step",
            _ => "steady runs count iterations, not time: limit them with maximum steps",
        })
    }
}

/// What a run of the case advances by, which decides the stopping criteria that apply to it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RunKind {
    /// Lattice Boltzmann: time steps, always in time.
    Lattice,
    /// Steady finite volume: iterations towards a steady flow (pressure- or density-based).
    Steady,
    /// Transient finite volume: time steps, each of inner iterations.
    Transient,
}

impl RunKind {
    /// "steady runs", for messages.
    pub fn runs(self) -> &'static str {
        match self {
            RunKind::Lattice => "lattice Boltzmann runs",
            RunKind::Steady => "steady runs",
            RunKind::Transient => "transient runs",
        }
    }
}

/// Iterations after which a steady run stops when no criterion limits it (no maximum steps or
/// wall-clock time); the case check says so (rule `stopping.no_limit`).
pub const STEADY_ITERATION_CAP: usize = 2000;
/// The residual limit a steady finite-volume run gets: every residual below 1e-5.
pub const RESIDUAL_LIMIT: f64 = 1e-5;

/// The stopping criteria FluidCraft gives a run of `kind` when a case switches to it, as
/// STAR-CCM+ makes its automatic criteria when the solver changes: a steady run stops when
/// every residual is below [`RESIDUAL_LIMIT`] ("Residual limit") or after
/// [`STEADY_ITERATION_CAP`] iterations ("Maximum steps"); a time step of a finite-volume run in
/// time ends after [`MAX_INNER_ITERATIONS`] inner iterations ("Maximum inner iterations") or
/// once its residuals are below [`INNER_RESIDUAL_LIMIT`] ("Inner residuals below"). They are
/// ordinary criteria, to change or delete.
pub fn automatic_criteria(kind: RunKind) -> Vec<StopCriterion> {
    match kind {
        RunKind::Steady => vec![
            StopCriterion::new(StopKind::Residual { equations: vec![], below: RESIDUAL_LIMIT }),
            StopCriterion::new(StopKind::Steps { steps: STEADY_ITERATION_CAP }),
        ],
        RunKind::Transient => vec![
            StopCriterion::new(StopKind::MaxInnerIterations { iterations: MAX_INNER_ITERATIONS }),
            StopCriterion::new(StopKind::InnerResiduals { below: INNER_RESIDUAL_LIMIT }),
        ],
        RunKind::Lattice => vec![],
    }
}

/// The most inner iterations a time step of a finite-volume run in time takes, as its automatic
/// "Maximum inner iterations" (and when no criterion sets it).
pub const MAX_INNER_ITERATIONS: usize = 20;
/// The residuals below which a time step's inner iterations end, as its automatic "Inner
/// residuals below".
pub const INNER_RESIDUAL_LIMIT: f64 = 1e-5;

/// How the time steps of a finite-volume run in time end, from the enabled criteria of `list`:
/// after the fewest inner iterations a "Maximum inner iterations" allows ([`MAX_INNER_ITERATIONS`]
/// without one), or once the residuals are below the largest limit an "Inner residuals below"
/// sets (0, never, without one).
pub fn inner_iterations(list: &ObjectList<StopCriterion>) -> (usize, f64) {
    let on = || list.iter().filter(|c| c.enabled);
    let max = on().filter_map(|c| if let StopKind::MaxInnerIterations { iterations } = c.kind { Some(iterations.max(1)) } else { None }).min().unwrap_or(MAX_INNER_ITERATIONS);
    let below = on().filter_map(|c| if let StopKind::InnerResiduals { below } = c.kind { Some(below) } else { None }).fold(0.0, f64::max);
    (max, below)
}

/// Whether the enabled `Or` criteria of `list` that a run of `kind` checks are sure to end it:
/// a step or wall-clock limit, or for runs in time a physical-time or flow-through limit. A
/// convergence or residual criterion may never be met.
pub fn limits_run(list: &ObjectList<StopCriterion>, kind: RunKind) -> bool {
    list.iter().any(|c| {
        c.enabled
            && c.logic == Logic::Or
            && c.kind.applies_to(kind)
            && matches!(c.kind, StopKind::Steps { .. } | StopKind::WallTime { .. } | StopKind::PhysicalTime { .. } | StopKind::FlowThroughs { .. })
    })
}

/// The criteria of `list` that a run of `kind` checks.
pub fn applicable(list: &ObjectList<StopCriterion>, kind: RunKind) -> ObjectList<StopCriterion> {
    list.iter().filter(|c| c.kind.applies_to(kind)).cloned().collect()
}

fn fmt_seconds(s: f64) -> String {
    if s < 120.0 {
        format!("{s} s")
    } else if s < 7200.0 {
        format!("{:.0} min", s / 60.0)
    } else {
        format!("{:.1} h", s / 3600.0)
    }
}

/// Where a run is, for checking stopping criteria.
pub struct Progress<'a> {
    pub step: usize,
    /// Simulated time, s.
    pub time: f64,
    /// Wall-clock seconds since the run started.
    pub wall: f64,
    /// Time step, s (the first one when it varies).
    pub dt: f64,
    /// The time step changes from step to step (adaptive time steps): time limits compare the
    /// simulated time, not the count of steps of `dt`.
    pub dt_varies: bool,
    /// Simulated time for one flow-through, s.
    pub pass_time: f64,
    pub samples: &'a [Sample],
    pub reports: &'a ObjectList<Report>,
    pub ctx: ReportContext,
    /// The latest residuals of a steady run, for residual limits (empty for runs in time).
    pub residuals: &'a [fluidcraft_case::Residual],
}

impl Progress<'_> {
    /// What a relative change of report `r` about the value `at` is a share of: that value, and for a
    /// temperature how far it has gone from the one the flow starts at
    /// ([`fluidcraft_advisor::temperature_change`]).
    fn scale_of(&self, r: &Report, at: f64) -> f64 {
        match self.ctx.start.filter(|_| crate::reports::gives_temperatures(&self.reports.0, r)) {
            Some(start) => fluidcraft_advisor::temperature_change(at, start),
            None => at.abs(),
        }
    }
}

impl StopCriterion {
    pub fn new(kind: StopKind) -> StopCriterion {
        StopCriterion { name: kind.default_name(), enabled: true, logic: Logic::Or, group: None, kind }
    }

    /// The step at which this criterion is met, when that is known in advance.
    pub fn step_limit(&self, dt: f64, pass_time: f64) -> Option<usize> {
        let steps = |t: f64| (t / dt).ceil().max(1.0) as usize;
        match &self.kind {
            StopKind::PhysicalTime { seconds } => Some(steps(*seconds)),
            StopKind::FlowThroughs { passes } => Some(steps(passes * pass_time)),
            StopKind::Steps { steps } => Some(*steps),
            _ => None,
        }
    }

    pub fn met(&self, p: &Progress) -> bool {
        match &self.kind {
            StopKind::WallTime { seconds } => p.wall >= *seconds,
            StopKind::Residual { equations, below } => {
                let watched: Vec<f64> = p.residuals.iter().filter(|r| equations.is_empty() || equations.contains(&r.field)).map(|r| r.value).collect();
                !watched.is_empty() && watched.iter().all(|v| *v < *below)
            }
            StopKind::Asymptotic { report, window, tolerance, relative, start, basis } => {
                let Some(r) = p.reports.by_name(report) else {
                    return false;
                };
                let Some(last) = p.samples.last() else {
                    return false;
                };
                let at = |s: &Sample| basis.of(s);
                if at(last) < *start {
                    return false;
                }
                let t0 = at(last) - window;
                // the window must be covered by samples
                if at(&p.samples[0]) > t0 {
                    return false;
                }
                let start = p.samples.iter().rposition(|s| at(s) <= t0).unwrap_or(0);
                let vals = values_from(p, r, start);
                let (lo, hi) = vals.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(*v), b.max(*v)));
                let spread = hi - lo;
                let mean = vals.iter().sum::<f64>() / vals.len() as f64;
                let tol = if *relative { tolerance * p.scale_of(r, mean) } else { *tolerance };
                // the rest of the force stands still with it
                let rest = || match r.is_whole_force() && *relative && *basis == Basis::Iterations {
                    true => {
                        // the last fifth of the run is what the advice on it goes by
                        let (window, last_fifth) = (&p.samples[start..], &p.samples[p.samples.len() - p.samples.len() / 5..]);
                        force_moves(window).is_none_or(|(_, moves)| moves <= REST_OF_THE_FORCE * tolerance)
                            && ![window, last_fifth].into_iter().any(|samples| on_its_way(samples, REST_ON_ITS_WAY * tolerance))
                    }
                    false => true,
                };
                // a report added while the run went has values only from then on: it settles
                // over a window that has them all
                vals.iter().all(|v| v.is_finite()) && spread <= tol && rest()
            }
            StopKind::ReportLimit { report, value, above, start, basis } => {
                let (Some(r), Some(last)) = (p.reports.by_name(report), p.samples.last()) else {
                    return false;
                };
                let v = values_from(p, r, p.samples.len() - 1)[0];
                basis.of(last) >= *start && if *above { v > *value } else { v < *value }
            }
            StopKind::StandardDeviation { report, samples, below, relative, start, basis } => {
                let Some((r, v)) = last_values(p, report, *samples, *start, *basis) else {
                    return false;
                };
                let n = v.len() as f64;
                let mean = v.iter().sum::<f64>() / n;
                let sd = (v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / n).sqrt();
                sd.is_finite() && sd <= if *relative { below * p.scale_of(r, mean) } else { *below }
            }
            StopKind::RelativeChange { report, samples, below, start, basis } => {
                let Some((r, v)) = last_values(p, report, samples + 1, *start, *basis) else {
                    return false;
                };
                v.windows(2).all(|w| (w[1] - w[0]).abs() <= below * p.scale_of(r, w[1]))
            }
            // a hair short of the limit, for the round-off of adding up the steps
            StopKind::PhysicalTime { seconds } if p.dt_varies => p.time >= seconds * (1.0 - 1e-12),
            StopKind::FlowThroughs { passes } if p.dt_varies => p.time >= passes * p.pass_time * (1.0 - 1e-12),
            _ => self.step_limit(p.dt, p.pass_time).is_some_and(|n| p.step >= n),
        }
    }
}

/// The report called `report` and its values in the last `n` (at least 2) samples, when there are
/// that many and the first of them is at or after `start`.
fn last_values<'a>(p: &Progress<'a>, report: &str, n: usize, start: f64, basis: Basis) -> Option<(&'a Report, Vec<f64>)> {
    let r = p.reports.by_name(report)?;
    let n = n.max(2);
    let tail = p.samples.get(p.samples.len().checked_sub(n)?..)?;
    (basis.of(&tail[0]) >= start).then(|| (r, values_from(p, r, p.samples.len() - n)))
}

/// The values of report `r` at the samples from `from` on: a statistic, an expression or a
/// report averaged over a window takes them from the whole run.
fn values_from(p: &Progress, r: &Report, from: usize) -> Vec<f64> {
    if r.needs_history() {
        crate::reports::series_of(p.reports, r, p.samples, &p.ctx)[from..].to_vec()
    } else {
        p.samples[from..].iter().map(|s| r.value(s, &p.ctx)).collect()
    }
}

/// The enabled criteria that end the run and are met now (an `And` one counts on its own), for
/// the tree's ticks.
pub fn met_now(list: &ObjectList<StopCriterion>, p: &Progress) -> Vec<String> {
    list.iter().filter(|c| c.enabled && c.kind.ends_run() && c.met(p)).map(|c| c.name.clone()).collect()
}

/// The step limit of a set of criteria: the earliest step at which an enabled `Or` criterion
/// with a known limit is met. `None` if the run has no such limit.
pub fn step_limit(list: &ObjectList<StopCriterion>, dt: f64, pass_time: f64) -> Option<usize> {
    list.iter().filter(|c| c.enabled && c.logic == Logic::Or).filter_map(|c| c.step_limit(dt, pass_time)).min()
}

/// The criterion that stops the run now, if any: an enabled `Or` criterion that is met, or
/// all enabled `And` criteria together.
pub fn should_stop(list: &ObjectList<StopCriterion>, p: &Progress) -> Option<String> {
    if let Some(c) = list.iter().find(|c| c.enabled && c.logic == Logic::Or && c.met(p)) {
        return Some(c.name.clone());
    }
    let and: Vec<&StopCriterion> = list.iter().filter(|c| c.enabled && c.logic == Logic::And && c.kind.ends_run()).collect();
    if !and.is_empty() && and.iter().all(|c| c.met(p)) {
        return Some(and.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(" and "));
    }
    None
}

// ----------------------------------------------------------------------------------------
// Monitors and scenes

/// A plot of one or more reports against time, or of the solver's residuals.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Monitor {
    pub name: String,
    /// Names of the reports drawn.
    pub reports: Vec<String>,
    #[serde(default)]
    pub x_axis: XAxis,
    /// Plot the residuals (how much the flow still changes per equation, log scale) instead
    /// of reports. STAR-CCM+/Fluent: the Residuals plot.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub residuals: bool,
    /// How a residual plot scales the residuals it shows ([`Normalisation`]); a steady run's
    /// Residual limit reads them as the case's residual plot shows them. Report plots ignore it.
    #[serde(default, skip_serializing_if = "Normalisation::is_solver")]
    pub normalisation: Normalisation,
    /// How the plot looks: its title, axes (log scale, locked range, sliding window, number
    /// format) and the line of each series. All automatic when absent.
    #[serde(default, skip_serializing_if = "PlotStyle::is_default")]
    pub style: PlotStyle,
    /// An XY plot: fields along line probes, across derived surfaces and on boundaries, instead
    /// of reports through the run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub xy: Option<XyPlot>,
    /// The folder ("group") it is drawn in under its tree folder; none: directly in the folder.
    /// Groups only organise the tree and never change a run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    /// Column pairs of file tables drawn beside the reports: measured data against results.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub tables: Vec<fluidcraft_case::table::TableSeries>,
    /// A histogram plot: how a field's values spread over cells or faces, in bins, from the
    /// run's fields, instead of reports through the run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub histogram: Option<crate::reports::Histogram>,
    /// A plot of reports draws every n-th sample or one every so many seconds, from a step or a
    /// time on (every sample from the first when left out). The run keeps them all.
    #[serde(default, skip_serializing_if = "crate::reports::Sampling::is_default")]
    pub sampling: crate::reports::Sampling,
    /// A plot of reports also draws each report's running mean over this window as a dashed line
    /// of the same colour ([`crate::reports::Window`]). None: no mean line.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub show_mean: Option<crate::reports::Window>,
    /// A plot of reports also draws, for each report that has a value for each surface
    /// ([`Report::per_surface`]), a line for each surface.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub show_each_surface: bool,
    /// A residual plot draws these equations only ("continuity", "Ux", "p", "k", …); every
    /// equation the solver reports when left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub equations: Option<Vec<String>>,
    /// Draw it in the HTML report (every kind of plot: reports, residuals, XY and histogram);
    /// on unless you untick it.
    #[serde(default = "yes", skip_serializing_if = "is_yes")]
    pub in_report: bool,
}

impl Monitor {
    /// A plot of `reports` against physical time.
    pub fn of(name: &str, reports: &[&str]) -> Monitor {
        Monitor {
            name: name.into(),
            reports: reports.iter().map(|r| r.to_string()).collect(),
            x_axis: XAxis::Time,
            residuals: false,
            normalisation: Normalisation::Solver,
            style: PlotStyle::default(),
            xy: None,
            histogram: None,
            sampling: Default::default(),
            show_mean: None,
            show_each_surface: false,
            equations: None,
            in_report: true,
            group: None,
            tables: vec![],
        }
    }

    /// The residual plot every new case has.
    pub fn residual_plot() -> Monitor {
        Monitor { name: "Residuals".into(), x_axis: XAxis::Step, residuals: true, ..Monitor::of("Residuals", &[]) }
    }

    /// A histogram plot of `field` of the cells (or faces) of `parts`.
    pub fn histogram(name: &str, histogram: crate::reports::Histogram) -> Monitor {
        Monitor { x_axis: XAxis::Step, histogram: Some(histogram), ..Monitor::of(name, &[]) }
    }

    /// An XY plot of `fields` on `parts` against `x`, from the flow as it is.
    pub fn xy(name: &str, parts: &[&str], x: XyAxis, fields: Vec<fluidcraft_case::scene::FieldRef>) -> Monitor {
        Monitor { x_axis: XAxis::Step, xy: Some(XyPlot { parts: parts.iter().map(|p| p.to_string()).collect(), x, fields, steps: vec![] }), ..Monitor::of(name, &[]) }
    }
}

/// What an XY plot draws ([`Monitor::xy`]): fields on line probes, derived surfaces (section
/// planes, isosurfaces, …) and boundaries against the distance along a line or X, Y or Z, such as
/// a velocity profile across a wake or the pressure along a hull section; from the flow as it is,
/// or from saved time steps of the run to see a profile develop (STAR-CCM+: XY plot; Fluent:
/// Solution XY Plot). Points on surfaces are their vertices, in order along the horizontal axis.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct XyPlot {
    /// Line probes, derived surfaces and boundaries the values are taken on, by name (a boundary
    /// as `Inlet` or `<region>/<boundary>`).
    pub parts: Vec<String>,
    /// The horizontal axis.
    #[serde(default)]
    pub x: XyAxis,
    /// The fields drawn: a series for each field on each part (and each step).
    pub fields: Vec<fluidcraft_case::scene::FieldRef>,
    /// Saved time steps of the run to draw, a series each; none: the flow as it is now.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub steps: Vec<u64>,
}

/// An XY plot's horizontal axis.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum XyAxis {
    /// The distance from a line probe's start; X on surfaces and boundaries.
    #[default]
    Distance,
    X,
    Y,
    Z,
}

impl XyAxis {
    pub const ALL: [XyAxis; 4] = [XyAxis::Distance, XyAxis::X, XyAxis::Y, XyAxis::Z];

    /// The axis title, with its unit.
    pub fn label(self) -> &'static str {
        match self {
            XyAxis::Distance => "Distance [m]",
            XyAxis::X => "X [m]",
            XyAxis::Y => "Y [m]",
            XyAxis::Z => "Z [m]",
        }
    }
}

/// How a residual plot scales the residuals it shows: STAR-CCM+'s Normalization of a residual
/// monitor, Fluent's Normalize in its residual monitors. The case's residual plot (the first
/// one) also says how a steady run's Residual limit reads them, so the numbers the plot shows
/// are the numbers that stop the run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Normalisation {
    /// Each equation's residual as the solver scales it: the finite-volume solver by the size
    /// of the equation's terms (as Fluent's scaled residuals), the lattice Boltzmann solver by
    /// its largest value over its first 5 measurements.
    #[default]
    Solver,
    /// Each equation's residual divided by its largest value over the run's first 5 iterations
    /// (a run in time: time steps), so the curves start at about 1: STAR-CCM+'s
    /// auto-normalisation.
    #[serde(rename = "first_5")]
    First5,
    /// Not normalised: each residual as the solver measures it. The lattice Boltzmann solver's
    /// are the root-mean-square change per step in lattice units; the finite-volume solver
    /// measures its residuals scaled by the size of each equation's terms, so they are the
    /// same as with Solver.
    Off,
}

impl Normalisation {
    pub const ALL: [Normalisation; 3] = [Normalisation::Solver, Normalisation::First5, Normalisation::Off];

    /// The id in case files and commands.
    pub fn id(self) -> &'static str {
        match self {
            Normalisation::Solver => "solver",
            Normalisation::First5 => "first_5",
            Normalisation::Off => "off",
        }
    }

    /// The word on the residual plot's panel.
    pub fn label(self) -> &'static str {
        match self {
            Normalisation::Solver => "Solver",
            Normalisation::First5 => "First 5 iterations",
            Normalisation::Off => "Off",
        }
    }

    /// What a residual plot with it shows, as a sentence.
    pub fn describe(self) -> &'static str {
        match self {
            Normalisation::Solver => {
                "Each equation's residual as the solver scales it: the finite-volume solver by the size of the equation's terms \
                 (as Fluent's scaled residuals), the lattice Boltzmann solver by its largest value over its first 5 measurements"
            }
            Normalisation::First5 => {
                "Each equation's residual divided by its largest value over the run's first 5 iterations (time steps of a run in \
                 time), so the curves start at about 1 (STAR-CCM+'s auto-normalisation)"
            }
            Normalisation::Off => {
                "Each residual as the solver measures it, not normalised: the lattice Boltzmann solver's root-mean-square change per \
                 step in lattice units; the finite-volume solver measures its residuals scaled by the size of each equation's terms, \
                 the same as Solver"
            }
        }
    }

    pub fn is_solver(&self) -> bool {
        *self == Normalisation::Solver
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum XAxis {
    #[default]
    Time,
    Step,
}

impl XAxis {
    /// The horizontal axis of a new monitor plot for a run of `kind`: a steady run has no
    /// time, so its plots count iterations (as STAR-CCM+ and Fluent plot them); other runs plot
    /// against the physical time.
    pub fn of_run(kind: RunKind) -> XAxis {
        if kind == RunKind::Steady {
            XAxis::Step
        } else {
            XAxis::Time
        }
    }
}

/// A view of the case that opens as a tab.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Scene {
    pub name: String,
    #[serde(flatten)]
    pub kind: SceneKind,
    /// How often a live scene is redrawn while the case runs.
    #[serde(default, skip_serializing_if = "SceneUpdate::is_default")]
    pub update: SceneUpdate,
    /// Draw it in the HTML report (a field scene or a velocity plane, from the run's saved
    /// fields); on unless you untick it.
    #[serde(default = "yes", skip_serializing_if = "is_yes")]
    pub in_report: bool,
    /// The folder ("group") it is drawn in under its tree folder; none: directly in the folder.
    /// Groups only organise the tree and never change a run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
}

fn is_yes(b: &bool) -> bool {
    *b
}

impl Scene {
    pub fn new(name: impl Into<String>, kind: SceneKind) -> Scene {
        Scene { name: name.into(), kind, update: SceneUpdate::default(), in_report: true, group: None }
    }
}

/// How often a live scene is redrawn during a run (STAR-CCM+: the scene's update trigger;
/// Fluent: the animation frequency). Each redraw reads one plane back from the GPU, so very
/// frequent updates of large grids cost some speed.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SceneUpdate {
    /// Redraw every this many units.
    pub every: f64,
    pub unit: UpdateUnit,
}

impl Default for SceneUpdate {
    fn default() -> Self {
        SceneUpdate { every: 1.0, unit: UpdateUnit::WallSeconds }
    }
}

impl SceneUpdate {
    pub fn is_default(&self) -> bool {
        *self == SceneUpdate::default()
    }

    /// The interval in time steps, when it is given by steps or simulated time.
    pub fn steps(&self, dt: f64) -> Option<usize> {
        match self.unit {
            UpdateUnit::Steps => Some((self.every.round() as usize).max(1)),
            UpdateUnit::SimSeconds => Some(((self.every / dt).round() as usize).max(1)),
            UpdateUnit::WallSeconds => None,
        }
    }

    /// The interval in wall-clock seconds, when it is given that way.
    pub fn wall(&self) -> Option<f64> {
        (self.unit == UpdateUnit::WallSeconds).then_some(self.every.max(0.05))
    }

    /// Plain-language form, e.g. "every 10 steps".
    pub fn describe(&self) -> String {
        let n = self.every;
        let num = if n.fract() == 0.0 { format!("{n:.0}") } else { format!("{n}") };
        match self.unit {
            UpdateUnit::Steps if n == 1.0 => "every step".into(),
            UpdateUnit::Steps => format!("every {num} steps"),
            UpdateUnit::SimSeconds => format!("every {num} s of simulated time"),
            UpdateUnit::WallSeconds => format!("every {num} s (wall clock)"),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum UpdateUnit {
    /// Time steps (iterations).
    Steps,
    /// Seconds of simulated (physical) time.
    SimSeconds,
    /// Seconds of real time on the clock.
    WallSeconds,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SceneKind {
    /// The part inside its tunnel.
    Geometry,
    /// Velocity magnitude on a plane across Z: through the middle of the domain, or through that of the parts where
    /// the first passes beside them, as above a car on its road ([`crate::tunnel::picture_plane`]).
    VelocityHorizontal,
    /// Velocity magnitude on a plane across Y, placed the same way.
    VelocityVertical,
    /// The named mesh, with any others drawn in the same scene (e.g. the LBM lattice and a
    /// finite-volume mesh over it).
    Mesh {
        mesh: String,
        /// More meshes shown with it, by name, drawn over it in this order.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        also: Vec<String>,
    },
    /// Anything drawn from the solution's fields, built from displayers: surfaces and section
    /// planes coloured by any scalar, vector or tensor component, isosurfaces, streamlines,
    /// vector arrows and thresholds (STAR-CCM+: a scene with scalar, vector and streamline
    /// displayers; Fluent: graphics objects).
    Field(fluidcraft_case::scene::FieldScene),
}

impl SceneKind {
    pub fn default_name(&self) -> String {
        match self {
            SceneKind::Geometry => "Geometry".into(),
            SceneKind::VelocityHorizontal => "Velocity, Z section".into(),
            SceneKind::VelocityVertical => "Velocity, Y section".into(),
            SceneKind::Mesh { mesh, also } if also.is_empty() => format!("Mesh: {mesh}"),
            SceneKind::Mesh { .. } => "Meshes".into(),
            SceneKind::Field(f) => f.displayers.first().map_or_else(|| "Field scene".into(), |d| d.name.clone()),
        }
    }
}

// ----------------------------------------------------------------------------------------
// The case

#[derive(Clone, Debug, PartialEq)]
pub struct Case {
    /// Part, fluid and inlet. Its `cells`, `collision` and `flow_throughs` are kept in step
    /// with the mesh, solver and stopping criteria by [`Case::tunnel_opts`].
    pub tunnel: TunnelOpts,
    pub meshes: ObjectList<MeshSpec>,
    pub solver: SolverSpec,
    pub stopping: ObjectList<StopCriterion>,
    pub reports: ObjectList<Report>,
    pub monitors: ObjectList<Monitor>,
    /// Tables of numbers (Tools > Tables; `[[tables]]`): measurements read from CSV files,
    /// plotted against results ("File tables"), and values of fields on boundaries and derived
    /// parts extracted from a run's fields ("Extracted tables").
    pub tables: ObjectList<fluidcraft_case::table::Table>,
    pub scenes: ObjectList<Scene>,
    /// Fields made from others by expressions, usable wherever a field is ("Field functions").
    pub field_functions: ObjectList<fluidcraft_case::scene::FieldFunction>,
    /// Shapes made once for scenes to draw on, seed from and probe ("Derived parts").
    pub derived_parts: ObjectList<fluidcraft_case::scene::DerivedPart>,
    /// Cameras saved under a name, for any field scene to look from ("Named views").
    pub views: ObjectList<fluidcraft_case::scene::NamedView>,
    /// The parameter study over part values (`[study]`), empty when there is none.
    pub study: crate::study::Study,
    /// The study of the wind comfort round the case's buildings (`[wind_comfort]`), None when there is none.
    pub wind_comfort: Option<fluidcraft_case::wind_comfort::WindComfort>,
    /// What is simulated, in solver-neutral terms (`[setup]`): parts, physics, regions with
    /// boundaries, bodies. Objects the wind-tunnel template made follow `tunnel` (see
    /// [`Case::sync_setup`]).
    pub setup: fluidcraft_case::setup::Setup,
    /// The tunnel settings the setup was last built from: those the template uses, the others
    /// at their defaults.
    #[doc(hidden)]
    pub template_inputs: TunnelOpts,
    /// The speed of the wind tunnel's main inlet when the setup was last brought in step with
    /// the tunnel: when it differs, you changed the inlet, and the tunnel's speed follows.
    #[doc(hidden)]
    pub inlet_synced: crate::model::Memo<f64>,
    /// The report the run was mostly made for ([`Case::headline_report`]) when the setup was last
    /// brought in step: when it is another now, the criterion on it follows.
    #[doc(hidden)]
    pub answer_synced: crate::model::Memo<String>,
    /// What the case's own reports were chosen by when they were last brought in step with its flow
    /// ([`Case::fit_reports`]).
    #[doc(hidden)]
    pub reports_synced: crate::model::Memo<crate::model::ReportsFor>,
    /// The directions of the standard force reports ([`Case::standard_directions`]) when the setup was last
    /// brought in step: when they are others now, the flow of a 2D case was turned, and the reports follow.
    #[doc(hidden)]
    pub directions_synced: crate::model::Memo<[[f64; 3]; 3]>,
    /// Deviations from best practice the user accepted, each with the reason (the advisor's
    /// advice at that node then shows as accepted instead of as a warning).
    pub accepted: Vec<fluidcraft_advisor::Accepted>,
    /// Named values expressions use ("Global parameters"; `[[parameters]]`).
    pub parameters: ObjectList<fluidcraft_case::params::Parameter>,
    /// Numbers of the case that follow an expression of the parameters (`[[bindings]]`); see
    /// [`Case::apply_bindings`].
    pub bindings: Vec<fluidcraft_case::params::Binding>,
    /// The case's own preferred units (`[units]`), set so a shared case opens in its author's
    /// units; None: the person's own ([`fluidcraft_case::units::user`]). Values stay SI.
    pub units: Option<fluidcraft_case::units::Preferred>,
}

impl Default for Case {
    fn default() -> Self {
        Case::from_tunnel(unevenly_started(TunnelOpts::default()))
    }
}

/// `o` with the weak swirl that the lattice Boltzmann runs of a new case start with
/// ([`crate::tunnel::InitOpts::disturbance`]).
fn unevenly_started(mut o: TunnelOpts) -> TunnelOpts {
    o.init.disturbance = crate::tunnel::START_DISTURBANCE;
    o
}

/// Kinds of object that are referred to by name.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Kind {
    Mesh,
    Stop,
    Report,
    Monitor,
    Scene,
    /// A field made from others by an expression.
    FieldFunction,
    /// A shape scenes draw on, seed from and probe.
    DerivedPart,
    /// A named value expressions use ("Global parameter").
    Parameter,
    /// Tables of numbers: measurements read from a CSV file ("File table") and values of fields
    /// on parts, in rows ("Extracted table").
    Table,
}

/// What a kind of object is called in messages: "scene", "field function", ...
pub fn kind_word(kind: Kind) -> &'static str {
    match kind {
        Kind::Mesh => "mesh",
        Kind::Stop => "stopping criterion",
        Kind::Report => "report",
        Kind::Monitor => "plot",
        Kind::Scene => "scene",
        Kind::FieldFunction => "field function",
        Kind::DerivedPart => "derived part",
        Kind::Parameter => "parameter",
        Kind::Table => "table",
    }
}

/// The simulation tree's path of an object, e.g. `reports/Drag force` (the same paths Studio's
/// tree and the command layer use).
pub fn node_path(kind: Kind, name: &str) -> NodePath {
    let folder = match kind {
        Kind::Mesh => "meshes",
        Kind::Stop => "stopping",
        Kind::Report => "reports",
        Kind::Monitor => "plots",
        Kind::Scene => "scenes",
        Kind::FieldFunction => "field_functions",
        Kind::DerivedPart => "derived_parts",
        Kind::Parameter => "parameters",
        Kind::Table => "tables",
    };
    NodePath(format!("{folder}/{name}"))
}

/// A problem with a case: errors prevent a run, warnings do not. The short form of
/// [`CaseIssue`], which [`Case::issues`] gives with tree node and fix.
#[derive(Clone, Debug, PartialEq)]
pub struct Issue {
    pub error: bool,
    pub message: String,
}

/// Something of the setup that names surfaces of the mesh ([`Case::surface_users`]).
struct SurfaceUser {
    node: NodePath,
    rule: &'static str,
    surfaces: Vec<String>,
    /// A run ends in an error at one that the mesh has not.
    stops: bool,
    /// What follows "mesh M has no surface S" when the mesh has some of them (None: it does with those), and when it has none.
    some_gone: Option<String>,
    all_gone: String,
}

impl Case {
    /// The standard set of objects for a wind-tunnel run with these settings.
    pub fn from_tunnel(o: TunnelOpts) -> Case {
        let meshes: ObjectList<MeshSpec> = [MeshSpec::new("Lattice", MeshKind::Lattice { cells: o.cells })].into_iter().collect();
        let x = [1.0, 0.0, 0.0];
        Case {
            solver: SolverSpec { mesh: "Lattice".into(), method: SolverMethod::Lbm { collision: o.collision, gpu: true }, collision_choice: Some(crate::preflight::initial_collision(o.collision)), autosave: None, save_fields: None, criteria_shown: true, step_size: None, numerics: Default::default(), linear_solver: Default::default(), amg: Default::default(), precision: Some(if o.precision == Precision::Double {
                    fluidcraft_case::Resolved::user(Precision::Double)
                } else {
                    crate::preflight::auto_precision(&SolverMethod::Lbm { collision: o.collision, gpu: true })
                }),
            },
            stopping: [StopCriterion::new(StopKind::FlowThroughs { passes: o.flow_throughs })].into_iter().collect(),
            reports: [
                Report::force("Drag force", x),
                Report::coefficient("Drag coefficient", x),
                Report::force("Lift force", [0.0, 0.0, 1.0]),
                Report::force("Side force", [0.0, 1.0, 0.0]),
            ]
            .into_iter()
            .collect(),
            monitors: [
                Monitor::of("Drag coefficient monitor", &["Drag coefficient"]),
                Monitor::of("Force monitor", &["Drag force", "Side force", "Lift force"]),
                Monitor::residual_plot(),
            ]
            .into_iter()
            .collect(),
            scenes: [
                ("Geometry", SceneKind::Geometry),
                ("Mesh", SceneKind::Mesh { mesh: "Lattice".into(), also: vec![] }),
                ("Velocity, Z section", SceneKind::VelocityHorizontal),
                ("Velocity, Y section", SceneKind::VelocityVertical),
            ]
            .into_iter()
            .map(|(n, k)| Scene::new(n, k))
            .collect(),
            meshes,
            field_functions: ObjectList::default(),
            derived_parts: ObjectList::default(),
            views: ObjectList::default(),
            study: Default::default(),
            wind_comfort: None,
            setup: Case::wind_tunnel_setup(&o),
            template_inputs: crate::model::template_inputs(&o),
            inlet_synced: crate::model::Memo(Some(o.speed)),
            answer_synced: crate::model::Memo(Some("Drag coefficient".into())),
            reports_synced: crate::model::Memo(Some(crate::model::ReportsFor::default())),
            directions_synced: Default::default(),
            tunnel: o,
            accepted: vec![],
            parameters: ObjectList::default(),
            tables: ObjectList::default(),
            bindings: vec![],
            units: None,
        }
    }

    /// Make the finite-volume solver's turbulence model your pick, which stays whatever the flow. [`Edit::SetSolver`]
    /// takes k-ω SST, the default, for a choice left to FluidCraft, and it is none where a command names it.
    pub fn pick_the_solvers_turbulence(&mut self) {
        let SolverMethod::FvRans { turbulence, .. } = self.solver.method else { return };
        for c in self.setup.physics.0.iter_mut() {
            c.pick_turbulence(turbulence.turbulence());
        }
        self.setup.resolve();
        self.setup.refresh_auto();
    }

    /// A case a person starts: [`Case::from_tunnel`] on the pressure-based finite-volume solver
    /// (the established engineering method) with its automated mesh. The lattice Boltzmann
    /// solver stays one pick away (Solver > Method), and [`Case::default`] stays on it.
    pub fn starting(o: TunnelOpts) -> Case {
        let mut c = Case::from_tunnel(unevenly_started(o));
        let method = SolverMethod::FvRans { time: TimeScheme::default(), turbulence: RansModel::default() };
        let _ = c.apply(Edit::SetSolver { method });
        c
    }

    /// Whether the first region has a sea mesh plan: the automated mesh is then made from it,
    /// as one sea with the hull cut in (whole-domain motion) or as the sea and a hull zone
    /// (overset).
    pub fn meshes_from_sea_plan(&self) -> bool {
        self.setup.regions.get(0).is_some_and(|r| r.sea_mesh.is_some())
    }

    /// The mesh the solver runs on.
    pub fn active_mesh(&self) -> Option<&MeshSpec> {
        self.meshes.by_name(&self.solver.mesh)
    }

    /// The reference values of a 2D case: the active mesh is a 2D file mesh (one cell thick, empty
    /// front and back). The chord is how far the body reaches along X: the walls that are not
    /// as long as half the domain (a channel's walls are, an airfoil's or a cylinder's are not);
    /// None when the surfaces were kept without their reach (a case made before it was recorded,
    /// import the mesh again), or when no wall is that short.
    pub fn two_d(&self) -> Option<TwoD> {
        let MeshKind::Polyhedral { source: PolySource::File { unit, thickness_2d, surfaces, .. } } = &self.active_mesh()?.kind else { return None };
        if !surfaces.iter().any(|s| s.kind == "empty") {
            return None;
        }
        let thickness = thickness_2d.unwrap_or(THICKNESS_2D);
        let reach = |l: &mut f64, h: &mut f64, e: [f64; 2]| {
            *l = l.min(e[0]);
            *h = h.max(e[1]);
        };
        let (mut dl, mut dh) = (f64::INFINITY, f64::NEG_INFINITY);
        for s in surfaces.iter().filter(|s| s.kind != "empty") {
            if let Some(e) = s.x_extent {
                reach(&mut dl, &mut dh, e);
            }
        }
        let (mut bl, mut bh) = (f64::INFINITY, f64::NEG_INFINITY);
        for s in surfaces.iter().filter(|s| s.kind != "empty" && self.is_wall(s)) {
            if let Some(e) = s.x_extent.filter(|e| e[1] - e[0] < 0.5 * (dh - dl)) {
                reach(&mut bl, &mut bh, e);
            }
        }
        let chord = (bh > bl).then(|| (bh - bl) * unit.metres());
        Some(TwoD { thickness, chord })
    }

    /// Whether surface `s` of an imported mesh is a wall: its boundary is, or without one its name.
    pub(crate) fn is_wall(&self, s: &MeshSurface) -> bool {
        let taken = self.setup.regions.get(0).and_then(|r| r.boundary_for(&s.name));
        taken.map_or(s.kind == "wall", |b| matches!(b.kind, fluidcraft_case::setup::BoundaryKind::Wall { .. }))
    }

    /// The chord and the thickness of a 2D case's body, m, whose product its coefficients divide by:
    /// they are then those of the section for any thickness. None in 3D, and where the chord is not
    /// known.
    pub fn section(&self) -> Option<(f64, f64)> {
        let t = self.two_d()?;
        Some((t.chord?, t.thickness))
    }

    /// The report a run of the case is mostly made for, as far as its reports tell: how hot a solid
    /// that makes heat gets, else what the flow is asked for ([`Case::flow_report`]). The run stops
    /// when it settles ([`crate::preflight::set_level`]), and what a run found leads with it.
    pub fn headline_report(&self) -> Option<&Report> {
        self.solid_temperatures().into_iter().find(|t| t.1).map(|t| t.0).or_else(|| self.flow_report())
    }

    /// The report that tells most of the flow itself: the drag coefficient (a force coefficient along
    /// +X), else the first force coefficient; with the fluid inside the parts the first pressure
    /// drop, or the first moment in a tank that nothing flows through. Where a pressure drives the flow
    /// ([`Case::flow_by_pressure`]) it is how much flows.
    pub fn flow_report(&self) -> Option<&Report> {
        if self.flow_by_pressure().is_some() {
            use crate::reports::SurfaceStat::{MassFlow, VolumeFlow};
            let out = self.outlets();
            let all_of_it = |parts: &[String]| parts.len() == out.len() && out.iter().all(|o| parts.contains(o));
            if let Some(r) = self.reports.iter().find(|r| matches!(&r.kind, ReportKind::Surface { statistic: MassFlow | VolumeFlow, parts, .. } if all_of_it(parts))) {
                return Some(r);
            }
        }
        if self.fluid_inside() {
            let drop = self.reports.iter().find(|r| matches!(r.kind, ReportKind::PressureDrop { .. }) && self.has_its_sides(r));
            let moment = |r: &&Report| matches!(r.kind, ReportKind::Moment { .. } | ReportKind::MomentCoefficient { .. });
            if let Some(r) = drop.or_else(|| self.reports.iter().find(moment)) {
                return Some(r);
            }
        }
        let along = |r: &&Report| matches!(r.kind, ReportKind::ForceCoefficient { direction, .. } if direction[0] > 0.9);
        self.reports.iter().find(along).or_else(|| self.reports.iter().find(|r| matches!(r.kind, ReportKind::ForceCoefficient { .. })))
    }

    /// The report of how warm the fluid inside the parts is where it leaves: the average of its temperature over what flows
    /// out through one of the outlets, or more.
    pub fn outlet_temperature(&self) -> Option<&Report> {
        let outlets = self.fluid_inside().then(|| self.outlets())?;
        let there = |parts: &[String]| !parts.is_empty() && parts.iter().all(|p| outlets.contains(p));
        self.reports.iter().find(
            |r| matches!(&r.kind, ReportKind::Surface { statistic: crate::reports::SurfaceStat::MassFlowAverage, field, parts, .. } if field.name == "Temperature" && there(parts)),
        )
    }

    /// The reports of how warm the solids are, each with whether one of its solids makes heat: for a
    /// chip in the wind that is what the run is made for, and what it found leads with it.
    pub fn solid_temperatures(&self) -> Vec<(&Report, bool)> {
        let solids = |r: &Report| r.parts().iter().map(|n| self.setup.solids.by_name(n)).collect::<Option<Vec<_>>>().filter(|v| !v.is_empty());
        let of = self.reports.iter().filter(|r| matches!(r.kind, ReportKind::Volume { .. }) && crate::reports::gives_temperatures(&self.reports.0, r));
        of.filter_map(|r| Some((r, solids(r)?.iter().any(|s| s.makes_heat())))).collect()
    }

    /// What a relative change of report `name` is a share of, in words after the share ("within 1 %
    /// of its change from the start temperature"): nothing for the report's value.
    pub fn share_of(&self, name: &str) -> &'static str {
        let warm = |r: &Report| self.start_temperature().is_some() && crate::reports::gives_temperatures(&self.reports.0, r);
        if self.reports.by_name(name).is_some_and(warm) {
            " of its change from the start temperature"
        } else {
            ""
        }
    }

    /// What a criterion on the report `name` of a steady run asks of the rest of the force, in words that follow the
    /// share `tolerance` of its own ([`rest_stands`]), or nothing.
    pub fn rest_within(&self, name: &str, tolerance: f64) -> String {
        match self.reports.by_name(name) {
            Some(r) if r.is_whole_force() => format!(" and the rest of the force within {}", rest_stands(tolerance)),
            _ => String::new(),
        }
    }

    /// The temperature the flow of the case's first region starts at, K; None without heat.
    pub fn start_temperature(&self) -> Option<f64> {
        let region = self.setup.regions.get(0)?;
        Some(self.setup.physics.by_name(&region.physics)?.energy.as_ref()?.initial_temperature)
    }

    /// Cells across the part of the active lattice mesh.
    pub fn lattice_cells(&self) -> Option<usize> {
        match self.active_mesh()?.kind {
            MeshKind::Lattice { cells } => Some(cells),
            _ => None,
        }
    }

    pub fn gpu(&self) -> bool {
        matches!(self.solver.method, SolverMethod::Lbm { gpu: true, .. })
    }

    /// What reads field `name` (a field function): field scenes, derived parts made from it
    /// (isosurfaces, thresholds) and other field functions, as (kind, name), in tree order.
    pub fn field_users(&self, name: &str) -> Vec<(Kind, String)> {
        let mut v = vec![];
        for s in self.scenes.iter() {
            if matches!(&s.kind, SceneKind::Field(f) if f.fields().contains(&name)) {
                v.push((Kind::Scene, s.name.clone()));
            }
        }
        for p in self.derived_parts.iter() {
            if p.field().is_some_and(|f| f.name == name) {
                v.push((Kind::DerivedPart, p.name.clone()));
            }
        }
        for f in self.field_functions.iter() {
            if f.name != name && f.references().iter().any(|r| r == name) {
                v.push((Kind::FieldFunction, f.name.clone()));
            }
        }
        for t in self.tables.iter().filter(|t| t.reads_field(name)) {
            v.push((Kind::Table, t.name.clone()));
        }
        for r in self.reports.iter() {
            if matches!(&r.kind, ReportKind::Surface { statistic, field, .. } if statistic.uses_field() && field.name == name) {
                v.push((Kind::Report, r.name.clone()));
            }
        }
        v
    }

    /// The setup's first part: its name and surfaces. What names the surfaces of a part read from one STL
    /// file when the lattice solver takes forces per surface ([`crate::tunnel::read_surface`]).
    pub fn plain_part(&self) -> Option<(String, Vec<String>)> {
        self.setup.parts.iter().next().map(|p| (p.name.clone(), p.surfaces.clone()))
    }

    /// The lattice Boltzmann tunnel's size when you set it: the wind tunnel region's domain,
    /// unless it is automatic (then the tunnel is the lattice's own, [`crate::tunnel::extents`],
    /// with its floor at the part when the domain says so). Also the domain of a fluid inside the
    /// parts, which has no tunnel.
    pub fn tunnel_domain(&self) -> Option<fluidcraft_case::setup::Domain> {
        self.setup.regions.get(0).filter(|r| self.is_tunnel_region() && (!r.domain.automatic || r.domain.z_min == 0.0 || r.domain.is_inside())).map(|r| r.domain.clone())
    }

    /// Write every direction and placement that refers to a frame as the lab one it means, and
    /// drop the references: what a run is made from ([`Setup::resolve_frames`] for the setup's
    /// inlets; the wind tunnel's parts' placements here). The case keeps its frames. Returns what
    /// could not be resolved, which [`Case::issues`] reports first.
    pub fn resolve_frames(&mut self) -> Vec<String> {
        let mut problems = self.setup.resolve_frames();
        for p in self.tunnel.parts.iter_mut().filter(|p| p.placement.frame.is_some()) {
            match p.in_lab(&self.setup) {
                Ok(lab) => *p = lab,
                Err(e) => problems.push(e),
            }
        }
        problems
    }

    /// The case as a run has it, with its parts where they stand: [`Case::resolve_frames`] on a copy of one that refers to
    /// frames, else the case itself. What is measured, meshed or drawn before a run is made from this too.
    pub fn in_lab(&self) -> Cow<'_, Case> {
        if !self.parts_in_frames() && !self.setup.regions.iter().any(|r| r.boundaries.iter().any(|b| b.direction_frame.is_some())) {
            return Cow::Borrowed(self);
        }
        let mut c = self.clone();
        c.resolve_frames();
        Cow::Owned(c)
    }

    /// The wind tunnel's parts where they stand, as [`Case::in_lab`] has them. A part whose frame cannot be resolved is as it
    /// is written, and [`Case::issues`] says why.
    pub fn parts_in_lab(&self) -> Cow<'_, [crate::parts::Part]> {
        if !self.parts_in_frames() {
            return Cow::Borrowed(&self.tunnel.parts);
        }
        Cow::Owned(self.tunnel.parts.iter().map(|p| p.in_lab(&self.setup).unwrap_or_else(|_| p.clone())).collect())
    }

    /// Whether one of the wind tunnel's parts is placed in a frame.
    fn parts_in_frames(&self) -> bool {
        self.tunnel.parts.iter().any(|p| p.placement.frame.is_some())
    }

    /// Tunnel settings for the solver, with grid, collision model and run length taken from
    /// the active mesh, the solver and the stopping criteria.
    pub fn tunnel_opts(&self) -> TunnelOpts {
        let mut o = self.tunnel_as_set();
        if matches!(self.solver.method, SolverMethod::Lbm { .. }) {
            o.carries = crate::carried::of(self, &mut o);
        }
        o
    }

    /// [`Case::tunnel_opts`] with the fluid as the case has it and nothing carried by it, which the setup is made from. A lattice run with
    /// heat takes the fluid as it is at the temperature that it starts at.
    pub(crate) fn tunnel_as_set(&self) -> TunnelOpts {
        let mut o = self.tunnel.clone();
        if let Some(c) = self.lattice_cells() {
            o.cells = c;
        }
        if let SolverMethod::Lbm { collision, .. } = self.solver.method {
            o.collision = collision;
            let p = self.solver.precision();
            o.precision = if crate::preflight::precision_available(&self.solver.method, p) { p } else { crate::preflight::auto_precision(&self.solver.method).value };
        }
        if let Some(p) = self.stopping.iter().filter(|c| c.enabled && c.logic == Logic::Or).find_map(|c| match c.kind {
            StopKind::FlowThroughs { passes } => Some(passes),
            _ => None,
        }) {
            o.flow_throughs = p;
        }
        // the outer faces as the setup's boundaries make them, and the tunnel's size as its
        // region's domain gives it when you set one
        o.faces = Some(self.tunnel_faces());
        o.domain = self.tunnel_domain();
        // the zones of the tunnel's region, and which way plants grow in them
        if let Some(r) = self.setup.regions.get(0).filter(|_| self.is_tunnel_region()) {
            o.zones = r.zones.iter().cloned().collect();
            let physics = self.setup.physics.by_name(&r.physics);
            o.up = fluidcraft_case::vegetation::up(physics.and_then(|c| c.gravity));
            o.wall_treatment = physics.map(|c| c.wall_treatment).unwrap_or_default();
        }
        if matches!(self.solver.method, SolverMethod::Lbm { .. }) {
            o.moving = crate::moving::walls(self, &o);
            o.rough = crate::moving::rough(self);
        }
        // the fluid is the material of the tunnel's physics; values set on the tunnel since the
        // setup was last made go to the material at the next sync, and a run before it has them
        if let Some(mut m) = self.tunnel_material() {
            if self.tunnel_fluid_changed() {
                (m.density, m.viscosity) = (o.rho, o.nu * o.rho);
            } else if !(crate::model::near(o.nu, m.nu()) && crate::model::near(o.rho, m.density)) {
                (o.nu, o.rho) = (m.nu(), m.density);
            }
            o.fluid = Some(m);
        }
        o
    }

    /// Problems that would stop the case from running, or make the run surprising.
    pub fn check(&self) -> Vec<Issue> {
        self.issues().into_iter().filter(|i| i.severity != Severity::Info).map(|i| Issue { error: i.is_error(), message: i.message }).collect()
    }

    /// Problems with the case, each at the tree node it belongs to and, where there is an
    /// obvious remedy, with a fix that is a command (`fix.command`, `fix.params`).
    pub fn issues(&self) -> Vec<CaseIssue> {
        let mut v = vec![];
        let solver = NodePath::from("solvers/solver");
        // a file table whose file could not be read (an extracted table's rows are read when asked)
        for t in self.tables.iter().filter(|t| t.extract.is_none() && t.rows.is_empty()) {
            v.push(
                CaseIssue::warning(node_path(Kind::Table, &t.name), format!("table \"{}\" has no data: its file {} is missing or cannot be read", t.name, t.file.display()))
                    .rule("table.no_data")
                    .hint("Reload file reads it again from where it was imported (table.reload with a path of the file when it moved)."),
            );
        }
        v.extend(self.table_value_issues());
        v.extend(self.function_issues());
        v.extend(self.inflow_issues());
        for m in &self.monitors.0 {
            for ts in &m.tables {
                let ok = self.tables.by_name(&ts.table).is_some_and(|t| t.column(&ts.x).is_some() && t.column(&ts.y).is_some());
                if !ok {
                    v.push(
                        CaseIssue::warning(node_path(Kind::Monitor, &m.name), format!("plot \"{}\" draws {} of table \"{}\", which is not there (the table or one of its columns has gone)", m.name, ts.y, ts.table))
                            .rule("table.series_missing")
                            .hint("Remove the series (monitor.table_series with remove) or reload the table with the column."),
                    );
                }
            }
        }
        if !self.solver.method.runnable() {
            let lbm = SolverMethod::Lbm { collision: self.tunnel.collision, gpu: true };
            v.push(
                CaseIssue::error(solver.clone(), format!("{} is in development and cannot run in this version yet", self.solver.method.describe()))
                    .rule("solver.not_runnable")
                    .fix("Use the lattice Boltzmann solver", "solver.set", json!({ "method": lbm })),
            );
        }
        // the density-based solver runs inviscid, laminar or k-ω SST flow: the physics must fit
        if let SolverMethod::FvDensity { .. } = self.solver.method {
            use fluidcraft_case::setup::Turbulence;
            for c in self.setup.physics.iter().filter(|c| !c.free_surface()) {
                let node = NodePath::new(&["physics", &c.name]);
                if !matches!(c.turbulence, Turbulence::Inviscid | Turbulence::Laminar | Turbulence::KOmegaSst) {
                    v.push(
                        CaseIssue::error(node.clone(), format!("the density-based solver runs inviscid, laminar or k-ω SST flow for now, and physics \"{}\" is {}", c.name, c.turbulence.label()))
                            .rule("physics.density_based_turbulence")
                            .fix("Use k-ω SST", "physics.set", json!({ "name": c.name, "turbulence": Turbulence::KOmegaSst.id() }))
                            .hint("Or laminar flow, or inviscid flow for shocks and pressure forces without friction. The other turbulence models run on the pressure-based solver."),
                    );
                }
            }
        }
        // the density-based run stops at conducting solids, at the first region's periodic pairs and
        // mesh interfaces and at its particles (api/src/fv.rs): the pressure-based solver takes them
        if let SolverMethod::FvDensity { .. } = self.solver.method {
            let fv = finite_volume(TimeScheme::default());
            let first = self.setup.regions.get(0);
            if !self.setup.solids.is_empty() {
                v.push(
                    CaseIssue::error(NodePath::new(&["solids"]), "conducting solids are not available with the density-based solver yet: it does not exchange heat with them, and the run stops")
                        .rule("solid.density_based")
                        .fix("Use the pressure-based finite-volume solver", "solver.set", json!({ "method": fv }))
                        .hint("Or delete the solids (setup.delete): the density-based solver runs the gas flow without them. The pressure-based solver takes a constant density, so a compressible gas becomes incompressible."),
                );
            }
            if let Some(r) = first.filter(|r| !r.periodic.is_empty() || !r.interfaces.is_empty()) {
                let what = match (r.periodic.is_empty(), r.interfaces.is_empty()) {
                    (false, false) => "periodic pairs and mesh interfaces",
                    (false, true) => "periodic pairs",
                    _ => "mesh interfaces",
                };
                v.push(
                    CaseIssue::error(NodePath::new(&["regions", &r.name]), format!("region \"{}\" has {what}, which the density-based solver does not join yet: the run stops", r.name))
                        .rule("periodic.density_based")
                        .fix("Use the pressure-based finite-volume solver", "solver.set", json!({ "method": fv }))
                        .hint("The pressure-based solver joins them for single-phase flow of constant density, so a compressible gas becomes incompressible. Or delete them (setup.delete)."),
                );
            }
            // (a free-surface physics has its own error, particles.free_surface)
            if let Some(c) = first.and_then(|r| self.setup.physics.by_name(&r.physics)).filter(|c| c.particles.is_some() && !c.free_surface()) {
                v.push(
                    CaseIssue::error(NodePath::new(&["physics", &c.name, "particles"]), format!("particles are tracked with the pressure-based finite-volume solver only, and the solver is {}: the run stops", self.solver.method.describe()))
                        .rule("particles.density_based")
                        .fix("Use the pressure-based finite-volume solver", "solver.set", json!({ "method": fv }))
                        .hint("Or switch the particles off (particles.set with particles null): the density-based solver runs the gas flow without them. The pressure-based solver takes a constant density, so a compressible gas becomes incompressible."),
                );
            }
        }
        // a viscosity law runs on the pressure-based finite-volume solver only
        if matches!(self.solver.method, SolverMethod::Lbm { .. }) {
            for c in self.setup.physics.iter() {
                let fluidcraft_case::setup::Phases::Single { material } = &c.phases else { continue };
                if self.setup.material(material.as_str()).is_some_and(|m| m.non_newtonian.is_some()) {
                    let fv = finite_volume(TimeScheme::default());
                    v.push(
                        CaseIssue::error(
                            NodePath::new(&["physics", &c.name]),
                            format!("material \"{material}\" is non-Newtonian, and the lattice Boltzmann solver takes a constant viscosity"),
                        )
                        .rule("solver.non_newtonian_lbm")
                        .fix("Use the pressure-based finite-volume solver", "solver.set", json!({ "method": fv }))
                        .hint("The pressure-based finite-volume solver follows the viscosity law cell by cell, on a polyhedral mesh."),
                    );
                }
            }
            v.extend(self.zones_left_out());
        }
        // melting and solidification run in the pressure-based finite-volume solver, in time
        if !matches!(self.solver.method, SolverMethod::FvRans { .. }) {
            for c in self.setup.physics.iter() {
                let fluidcraft_case::setup::Phases::Single { material } = &c.phases else { continue };
                if self.setup.material(material.as_str()).is_some_and(|m| m.phase_change.is_some()) {
                    let fv = finite_volume(TimeScheme::Transient);
                    v.push(
                        CaseIssue::error(
                            NodePath::new(&["physics", &c.name]),
                            format!("material \"{material}\" melts and solidifies, which the pressure-based finite-volume solver runs, and the solver is {}", self.solver.method.describe()),
                        )
                        .rule("solver.phase_change_fv")
                        .fix("Use the pressure-based finite-volume solver, transient", "solver.set", json!({ "method": fv })),
                    );
                }
            }
        }
        // an FSI coupling runs in the pressure-based finite-volume solver
        if let Some(f) = self.setup.fsi.get(0).filter(|_| !matches!(self.solver.method, SolverMethod::FvRans { .. })) {
            let fv = finite_volume(TimeScheme::default());
            v.push(
                CaseIssue::error(NodePath::new(&["fsi", &f.name]), format!("FSI \"{}\" runs with the pressure-based finite-volume solver, and the solver is {}", f.name, self.solver.method.describe()))
                    .rule("fsi.solver")
                    .fix("Use the pressure-based finite-volume solver", "solver.set", json!({ "method": fv })),
            );
        }
        let precision = self.solver.precision();
        if !crate::preflight::precision_available(&self.solver.method, precision) {
            let now = crate::preflight::auto_precision(&self.solver.method).value;
            if let (SolverMethod::Lbm { collision, gpu: true }, Precision::Double) = (self.solver.method.clone(), precision) {
                v.push(
                    CaseIssue::warning(solver.clone(), "this GPU has no 64-bit floats in its shaders, so it runs in single precision (32-bit); double precision runs on the CPU")
                        .rule("solver.precision_unavailable")
                        .fix("Run on the CPU in double precision", "solver.set", json!({ "method": SolverMethod::Lbm { collision, gpu: false } }))
                        .hint("Or keep the GPU and set the precision back to automatic (single). Apple GPUs (Metal) have no 64-bit floats; most NVIDIA, AMD and Intel GPUs do on Vulkan and DX12."),
                );
            } else {
                v.push(
                    CaseIssue::warning(
                        solver.clone(),
                        format!(
                            "{} precision for the {} solver comes in a later version; runs use {} for now",
                            precision.label(&self.solver.method),
                            if matches!(self.solver.method, SolverMethod::Lbm { .. }) { "lattice Boltzmann" } else { "finite-volume" },
                            now.label(&self.solver.method)
                        ),
                    )
                    .rule("solver.precision_unavailable")
                    .fix("Use automatic precision", "value.reset", json!({ "node": "solvers/solver", "field": "precision" })),
                );
            }
        }
        let fitting = self.meshes.iter().find(|m| m.kind.fits(&self.solver.method)).map(|m| m.name.clone());
        let use_mesh = |i: CaseIssue| match &fitting {
            Some(m) => i.fix(format!("Use mesh \"{m}\""), "solver.use_mesh", json!({ "mesh": m })),
            None => i,
        };
        match self.active_mesh() {
            None => v.push(use_mesh(CaseIssue::error(solver.clone(), format!("the solver's mesh \"{}\" does not exist; pick a mesh for the solver", self.solver.mesh)).rule("solver.mesh_missing"))),
            Some(m) if !m.kind.fits(&self.solver.method) => v.push(use_mesh(
                CaseIssue::error(node_path(Kind::Mesh, &m.name), format!("mesh \"{}\" ({}) does not suit the {} solver", m.name, m.kind.describe(), self.solver.method.describe())).rule("mesh.unsuitable"),
            )),
            _ => {}
        }
        for m in self.meshes.iter() {
            if let MeshKind::Polyhedral { source: PolySource::Automated { zones, controls, .. } } = &m.kind {
                for (z, p) in zones.iter().filter_map(|z| Some((z, z.problem()?))) {
                    let node = node_path(Kind::Mesh, &m.name).child("zones").child(&z.name);
                    let i = if m.name == self.solver.mesh { CaseIssue::error(node, p) } else { CaseIssue::warning(node, p) };
                    v.push(i.rule("mesh.zone_invalid"));
                }
                // sizes typed into the file by hand that cannot make a mesh
                if let Some(p) = controls.problem() {
                    let node = node_path(Kind::Mesh, &m.name);
                    let p = format!("{p} (value.reset hands it back to FluidCraft)");
                    let i = if m.name == self.solver.mesh { CaseIssue::error(node, p) } else { CaseIssue::warning(node, p) };
                    v.push(i.rule("mesh.controls_invalid"));
                }
            }
        }
        // every surface of the imported mesh a run would use needs a boundary: the run stops at one
        // without (a part's surface is a wall without one, a periodic pair or an interface joins one)
        if let Some(m) = self.active_mesh().filter(|m| m.kind.fits(&self.solver.method)) {
            if let (MeshKind::Polyhedral { source: PolySource::File { surfaces, .. } }, Some(r)) = (&m.kind, self.setup.regions.get(0)) {
                let parts = if surfaces.is_empty() { vec![] } else { self.setup.surfaces() };
                for s in surfaces.iter().filter(|s| s.kind != "empty") {
                    if r.boundary_for(&s.name).is_some() || r.joins(&s.name) || (parts.contains(&s.name) && !s.name.starts_with("domain/")) {
                        continue;
                    }
                    let b = fluidcraft_case::setup::Boundary::for_mesh_surface(&s.name, &s.kind, self.tunnel.speed);
                    let what = b.kind.type_of().words();
                    let message = format!("surface \"{}\" of mesh \"{}\" has no boundary in region \"{}\": the run would stop at it", s.name, m.name, r.name);
                    v.push(
                        CaseIssue::error(NodePath::new(&["meshes", &m.name]), message)
                            .rule("mesh.surface_unmapped")
                            .fix(format!("Add boundary \"{}\" ({what}, from its name)", s.name), "boundary.add", json!({"region": r.name, "boundary": b}))
                            .hint("Or tick the surface in the Surfaces of the boundary that should take it. The mesh's panel lists its surfaces with the boundary each goes to."),
                    );
                }
            }
        }
        v.extend(self.surfaces_not_in_the_mesh());
        // the generated mesh a run would use fails a quality check (they were checked when it was made)
        if let Some(m) = self.active_mesh().filter(|m| m.kind.fits(&self.solver.method)) {
            let bad: Vec<String> = m.to_look_at().into_iter().map(MeshCheck::to_look_at).collect();
            let past: Vec<String> = m.generated.iter().flat_map(|g| &g.quality).filter(|c| !c.ok).map(MeshCheck::to_look_at).collect();
            if !bad.is_empty() {
                let what = if bad.len() == 1 { "1 quality check to look at".to_string() } else { format!("{} quality checks to look at", bad.len()) };
                v.push(
                    CaseIssue::warning(node_path(Kind::Mesh, &m.name), format!("the generated mesh \"{}\" has {what}: {}", m.name, bad.join("; ")))
                        .rule("mesh.quality")
                        .hint("Right-click the mesh and choose Check mesh to see each limit. Repair invalid geometry before running. Other failures can slow convergence."),
                );
            } else if !past.is_empty() {
                v.push(
                    CaseIssue::info(node_path(Kind::Mesh, &m.name), format!("the generated mesh \"{}\" is {}", m.name, MeshCheck::fit_to_run(&past)))
                        .rule("mesh.quality")
                        .hint("There is nothing to do before a run. How much the mesh decides the answer shows when the case is run at a finer fidelity too."),
                );
            }
        }
        // a run in time with a fixed time step: its Courant number on the smallest cells of the generated mesh
        v.extend(self.courant_issue());
        let r = &self.tunnel.refinement;
        if r.dynamic && matches!(self.solver.method, SolverMethod::Lbm { .. }) {
            let mesh = node_path(Kind::Mesh, &self.solver.mesh);
            let mut on = r.clone();
            if r.mode == crate::tunnel::RefineMode::Off {
                on.mode = crate::tunnel::RefineMode::Auto;
                v.push(
                    CaseIssue::warning(mesh, "the boxes are set to follow the flow, but local refinement is off: there are no boxes to move")
                        .rule("mesh.follow_without_refinement")
                        .fix("Turn local refinement on (Auto)", "case.set", json!({ "refinement": on })),
                );
            } else if r.max_cells_m == 0.0 && self.gpu() {
                on.max_cells_m = 50.0;
                v.push(
                    CaseIssue::info(mesh, "the boxes follow the flow with no cell limit: they can grow past the GPU's memory; a limit raises the threshold instead")
                        .rule("mesh.follow_no_limit")
                        .fix("Limit to 50 M cells", "case.set", json!({ "refinement": on })),
                );
            }
        }
        // the lattice solver runs the wind tunnel: its boundaries must be ones it has
        if matches!(self.solver.method, SolverMethod::Lbm { .. }) && self.is_tunnel_region() {
            if let Some(r) = self.setup.regions.get(0) {
                let fv = finite_volume(TimeScheme::Steady);
                for (b, why, blocks) in crate::model::lbm_boundary_problems(r) {
                    let node = NodePath::new(&["regions", &r.name, &b]);
                    let i = if blocks { CaseIssue::error(node, why) } else { CaseIssue::warning(node, why) };
                    let i = i.rule("lbm.boundary_unsupported");
                    // (a side in still air, as the finite volumes have it: an outlet does as much here)
                    let still = |x: &fluidcraft_case::setup::Boundary| x.kind.draws_from_rest() && x.surfaces.iter().all(|s| s.starts_with("domain/"));
                    v.push(if r.boundaries.by_name(&b).is_some_and(still) {
                        i.fix("Make it a pressure outlet", "boundary.type", json!({ "region": r.name, "name": b, "type": "outlet" })).hint("Or use the finite-volume solver again.")
                    } else {
                        i.fix("Use the finite-volume solver", "solver.set", json!({ "method": fv })).hint("Or change the boundary's type: right-click it, then Type.")
                    });
                }
            }
        }
        let stopping = NodePath::from("stopping");
        let run = self.solver.method.run_kind();
        let steady = run == RunKind::Steady;
        // steady runs count iterations; runs in time stop after a few flow-throughs
        let (limit, after) = if steady {
            (StopCriterion::new(StopKind::Steps { steps: STEADY_ITERATION_CAP }), format!("stop after {STEADY_ITERATION_CAP} iterations"))
        } else {
            (StopCriterion::new(StopKind::FlowThroughs { passes: 3.0 }), "stop after 3 flow-throughs".to_string())
        };
        let enabled: Vec<&StopCriterion> = self.stopping.iter().filter(|c| c.enabled && c.kind.ends_run()).collect();
        if enabled.is_empty() {
            let what = if steady {
                format!("no stopping criterion is enabled: the run stops after {STEADY_ITERATION_CAP} iterations, a safety limit")
            } else {
                "no stopping criterion is enabled: the run goes on until you press Stop".to_string()
            };
            let i = CaseIssue::warning(stopping.clone(), what).rule("stopping.none");
            v.push(match self.stopping.iter().find(|c| c.kind.ends_run()) {
                Some(c) => i.fix(format!("Enable \"{}\"", c.name), "stopping.enable", json!({ "name": c.name, "enabled": true })),
                None => i.fix(format!("S{}", &after[1..]), "stopping.add", json!({ "criterion": limit })),
            });
        } else if !limits_run(&self.stopping, run) {
            let what = if steady {
                format!("no criterion limits the iterations (maximum steps or wall-clock time): the run stops after {STEADY_ITERATION_CAP} at the latest, a safety limit")
            } else {
                "only convergence criteria are set: the run may never stop on its own; add a time or step limit".to_string()
            };
            v.push(CaseIssue::warning(stopping.clone(), what).rule("stopping.no_limit").fix(format!("Also {after}"), "stopping.add", json!({ "criterion": limit })));
        }
        // criteria this kind of run does not check, but for the one that every case has from its start
        let from_the_start = StopKind::FlowThroughs { passes: TunnelOpts::default().flow_throughs };
        for c in self.stopping.iter().filter(|c| c.enabled && c.kind != from_the_start) {
            if let Some(why) = c.kind.not_applicable(run) {
                v.push(
                    CaseIssue::info(node_path(Kind::Stop, &c.name), format!("\"{}\" ({}) does not apply to {}, which ignore it: {why}", c.name, c.kind.describe(), run.runs()))
                        .rule("stopping.not_applicable")
                        .fix("Disable it", "stopping.enable", json!({ "name": c.name, "enabled": false })),
                );
            }
        }
        // a convergence criterion compares the samples in its window: a run takes one every
        // iteration of a steady run (which counts its time in iterations) and every time step of
        // a finite-volume run in time; with too few, two samples that agree stop the run
        let dt = self.setup.regions.get(0).and_then(|r| self.setup.physics.by_name(&r.physics)).map(|p| p.time_step.value).filter(|d| *d > 0.0);
        for c in self.stopping.iter().filter(|c| c.enabled && c.kind.applies_to(run)) {
            let StopKind::Asymptotic { report, window, basis, .. } = &c.kind else { continue };
            let widened = |w: f64| {
                let mut k = c.kind.clone();
                if let StopKind::Asymptotic { window, .. } = &mut k {
                    *window = w;
                }
                k
            };
            let (samples, fix) = match (run, basis) {
                (RunKind::Steady, _) => (*window, converged_default(report, run, None)),
                (RunKind::Transient, Basis::Iterations) => (*window, widened(MIN_WINDOW_SAMPLES)),
                (RunKind::Transient, Basis::Time) => match dt {
                    Some(dt) => (window / dt, widened(two_digits_up(MIN_WINDOW_SAMPLES * dt))),
                    None => continue,
                },
                // a lattice run samples every few hundred steps, as fast as it goes
                (RunKind::Lattice, _) => continue,
            };
            if samples + 1e-9 >= MIN_WINDOW_SAMPLES {
                continue;
            }
            let unit = if steady { "iterations" } else { "time steps" };
            let what = format!(
                "\"{}\" judges \"{report}\" over {} {unit}, fewer than {MIN_WINDOW_SAMPLES}: the run may stop as soon as two samples agree",
                c.name,
                fmt_count(samples)
            );
            let label = match &fix {
                StopKind::Asymptotic { window, start, tolerance, basis: Basis::Iterations, .. } if steady => {
                    format!("Judge it over {window} iterations from iteration {start}, within {} %", two_digits(tolerance * 100.0))
                }
                StopKind::Asymptotic { window, basis, .. } => format!("Widen the window to {window} {}", basis.unit()),
                _ => unreachable!("a convergence criterion"),
            };
            let object = StopCriterion { kind: fix, ..c.clone() };
            v.push(
                CaseIssue::warning(node_path(Kind::Stop, &c.name), what)
                    .rule("stopping.window_short")
                    .fix(label, "object.set", json!({ "kind": Kind::Stop, "name": c.name, "object": object })),
            );
        }
        for c in self.stopping.iter() {
            if let Some(report) = c.kind.report() {
                if self.reports.find(report).is_none() {
                    v.push(
                        CaseIssue::error(node_path(Kind::Stop, &c.name), format!("stopping criterion \"{}\" watches report \"{report}\", which does not exist", c.name))
                            .rule("stopping.report_missing")
                            .fix("Delete this criterion", "object.delete", json!({ "kind": Kind::Stop, "name": c.name })),
                    );
                }
            }
        }
        for m in self.monitors.iter() {
            let ok: Vec<&String> = m.reports.iter().filter(|r| self.reports.find(r).is_some()).collect();
            for r in m.reports.iter().filter(|r| self.reports.find(r).is_none()) {
                v.push(
                    CaseIssue::warning(node_path(Kind::Monitor, &m.name), format!("plot \"{}\" shows report \"{r}\", which does not exist", m.name))
                        .rule("plot.report_missing")
                        .fix("Remove it from the plot", "monitor.set_reports", json!({ "name": m.name, "reports": ok })),
                );
            }
            for p in m.style.problems() {
                v.push(CaseIssue::warning(node_path(Kind::Monitor, &m.name), format!("plot \"{}\": {p}; the plot draws as if it were not set", m.name)).rule("plot.style"));
            }
            // an XY plot draws on derived parts and boundaries the case has
            if let Some(xy) = &m.xy {
                let node = node_path(Kind::Monitor, &m.name);
                if xy.parts.is_empty() || xy.fields.is_empty() {
                    let what = if xy.parts.is_empty() { "no part: pick line probes, derived surfaces or boundaries" } else { "no field: pick one" };
                    v.push(CaseIssue::warning(node.clone(), format!("XY plot \"{}\" has {what} in its panel", m.name)).rule("plot.xy_empty"));
                }
                let surfaces = self.report_surfaces();
                for p in xy.parts.iter().filter(|p| !self.is_report_part(p, &surfaces)) {
                    v.push(
                        CaseIssue::warning(node.clone(), format!("XY plot \"{}\" is on \"{p}\", which is no derived part or boundary of the case: it draws nothing there", m.name))
                            .rule("plot.part_unknown")
                            .hint("Pick line probes, derived surfaces or boundaries in the plot's panel; a mesh surface is named as Part/surface."),
                    );
                }
            }
        }
        v.extend(self.reference_issues());
        let mut synced = self.clone();
        synced.sync_setup();
        v.extend(self.surface_report_issues(&synced));
        v.extend(synced.stat_report_issues());
        // the lattice has a turbulence model of its own: its run and the advisor say when a rough wall is smooth to it
        let lattice = matches!(synced.solver.method, SolverMethod::Lbm { .. }) && synced.is_tunnel_region();
        // with an ideal gas the pressure-based solver stops at what these say of the density-based one, which leaves it out
        let runner = synced.runner();
        let of_the_other = |i: &CaseIssue| runner == Some(Runner::Gas) && i.rule.ends_with(".density_based");
        v.extend(
            synced
                .setup
                .issues()
                .into_iter()
                .filter(|i| i.rule != "geometry.none" && !of_the_other(i) && !(i.rule == "boundary.roughness_unused" && lattice)),
        );
        // settings the solver of the run refuses or leaves out
        if let (Some(runner), Some(r)) = (runner, synced.setup.regions.get(0)) {
            // the start a wind tunnel has from its speed is not one you chose
            let tunnel_start = fluidcraft_case::setup::Initial::Uniform { velocity: [self.tunnel.speed, 0.0, 0.0] };
            let own_start = !synced.is_tunnel_region() || fluidcraft_case::initial::start_of(&synced.setup, r) != Some(&tunnel_start);
            v.extend(fluidcraft_case::left_out::issues(&synced.setup, r, runner).into_iter().filter(|i| own_start || i.rule != "physics.start_velocity_left_out"));
        }
        v.extend(synced.solver_settings_left_out());
        for p in self.tunnel.parts.iter().filter(|p| p.placement.frame.is_some()) {
            if let Err(e) = self.setup.frame_named(p.placement.frame.as_deref()) {
                v.push(CaseIssue::error(NodePath::new(&["geometry", &p.name]), format!("part \"{}\" is placed in a frame: {e}", p.name)).rule("part.frame_missing"));
            }
        }
        // a part that could not be made (SolidCraft is not installed, its file is gone or cannot
        // be read): the case has no geometry, and nothing else says why. A finite-volume run on an
        // imported mesh needs no part (the mesh file holds the geometry): then it is a warning.
        let own_mesh = self.solver.method.is_fv() && matches!(self.active_mesh().map(|m| &m.kind), Some(MeshKind::Polyhedral { source: PolySource::File { .. } }));
        let not_made = |node: NodePath, message: String, hint: &str| {
            let (issue, hint) = if own_mesh { (CaseIssue::warning(node, message), format!("{hint} The mesh file holds the geometry, so a run does not need it.")) } else { (CaseIssue::error(node, message), hint.to_string()) };
            issue.rule("part.not_made").hint(hint)
        };
        for p in &self.tunnel.parts {
            if let Some(e) = p.problem(std::path::Path::new(".")) {
                let why = e.strip_prefix(&format!("part \"{}\": ", p.name)).unwrap_or(&e);
                v.push(not_made(
                    NodePath::new(&["geometry", "parts", &p.name]),
                    format!("part \"{}\" could not be made: {why}", p.name),
                    "Once the cause is fixed, open the case again (case.open) or start the run (run.start): a part that could not be made is tried again then. Or give the part another source (parts.set) or delete it (parts.delete).",
                ));
            }
        }
        v.extend(self.inside_issues());
        // the wind tunnel's one STL file, imported with geometry.import (the file of a case that is
        // not a wind tunnel is not what it is made from)
        if self.tunnel.parts.is_empty() && !self.tunnel.stl.as_os_str().is_empty() && synced.is_tunnel_region() && !self.tunnel.stl.is_file() {
            let name = self.plain_part().map_or_else(|| "Part".to_string(), |(n, _)| n);
            v.push(not_made(
                NodePath::new(&["geometry", &name]),
                format!("part \"{name}\" could not be read: its file {} is not there", std::path::absolute(&self.tunnel.stl).unwrap_or_else(|_| self.tunnel.stl.clone()).display()),
                "Put the file back and open the case again (case.open) or start the run (run.start), or import the part from another file (geometry.import).",
            ));
        }
        // motion and launch checks of the bodies (geometry-based mass checks need the hull loaded)
        v.extend(fluidcraft_motion::setup::motion_issues(&synced.setup, |_| None));
        v.extend(synced.parameter_issues());
        v
    }

    /// The physics zones that have no effect in a lattice Boltzmann run ([`crate::zones::left_out`]). The
    /// advisor says it of nets (`bp.porous.solver`) and rotating zones (`bp.physics.rotation_solver`).
    fn zones_left_out(&self) -> Vec<CaseIssue> {
        use fluidcraft_case::zones::ZoneModel;
        let Some(r) = self.setup.regions.get(0) else { return vec![] };
        let fv = finite_volume(TimeScheme::default());
        r.zones
            .iter()
            .filter(|z| !matches!(z.model, ZoneModel::Net(_) | ZoneModel::Rotating(_)))
            .filter_map(|z| {
                let what = crate::zones::left_out(z)?;
                let issue = CaseIssue::warning(
                    NodePath::new(&["regions", &r.name, "zones", &z.name]),
                    format!("zone \"{}\" has no effect in this run: it is {what}, which the lattice Boltzmann solver leaves out of the flow", z.name),
                )
                .rule("solver.zone_lattice")
                .fix("Use the pressure-based finite-volume solver", "solver.set", json!({ "method": fv }));
                Some(match z.model {
                    ZoneModel::ActuatorDisk(_) => issue.hint("To keep the lattice solver, give the disk a thrust and a torque, or its open-water curve (zone.set)."),
                    _ => issue.hint("Actuator lines need a run in time of the pressure-based finite-volume solver."),
                })
            })
            .collect()
    }

    /// What stops a run of the fluid inside the parts ([`Case::fluid_inside`]).
    fn inside_issues(&self) -> Vec<CaseIssue> {
        let mut v = vec![];
        let Some(r) = self.setup.regions.get(0).filter(|r| r.domain.is_inside()) else { return v };
        let node = NodePath::new(&["regions", &r.name]);
        if matches!(self.solver.method, SolverMethod::Lbm { .. }) {
            let fv = finite_volume(TimeScheme::default());
            v.push(
                CaseIssue::error(node.clone(), format!("the fluid of region \"{}\" is inside the parts, and the lattice Boltzmann solver runs the flow around them only", r.name))
                    .rule("solver.inside_lattice")
                    .fix("Use the finite-volume solver", "solver.set", json!({ "method": fv })),
            );
            return v;
        }
        match self.active_mesh().map(|m| &m.kind) {
            // an imported mesh is the fluid as it was meshed elsewhere
            Some(MeshKind::Polyhedral { source: PolySource::File { .. } }) => return v,
            Some(MeshKind::Polyhedral { source: PolySource::Block { .. } }) => {
                v.push(
                    CaseIssue::error(node.clone(), format!("the fluid of region \"{}\" is inside the parts, and mesh \"{}\" is a plain block, which does not follow their walls", r.name, self.solver.mesh))
                        .rule("mesh.inside_block")
                        .hint("Use an automated mesh, which fills the inside of the parts (mesh.add, then solver.use_mesh)."),
                );
            }
            Some(MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } }) => {
                let mesh = NodePath::new(&["meshes", &self.solver.mesh]);
                let set = |field: &str, value: serde_json::Value| json!({ "node": mesh, "field": field, "value": value });
                if !controls.mesher.is_default() {
                    v.push(
                        CaseIssue::error(mesh.clone(), format!("the fluid of region \"{}\" is inside the parts, which is meshed with trimmed hexahedra only so far", r.name))
                            .rule("mesh.inside_mesher")
                            .fix("Use the trimmed mesher", "value.set", set("mesher", json!(Mesher::Trimmed.word()))),
                    );
                }
                if controls.adaptive_quality {
                    v.push(
                        CaseIssue::error(mesh.clone(), "adaptive mesh quality is for the flow around the parts, not inside them")
                            .rule("mesh.inside_adaptive")
                            .fix("Switch it off", "value.set", set("adaptive_quality", json!(false))),
                    );
                }
            }
            _ => {}
        }
        // while a study is planned its parts are not made
        if !crate::parts::is_planning() {
            // (a part that cannot be made has an issue of its own)
            match self.inside().filter(|_| self.tunnel.parts.iter().all(|p| p.problem(std::path::Path::new(".")).is_none())) {
                Some(Err(e)) => v.push(
                    CaseIssue::error(node, format!("the fluid of region \"{}\" is inside the parts, but {e}", r.name))
                        .rule("region.inside")
                        .hint("Import the part whose inside is the fluid (parts.add), or put the fluid around the parts (region.set, domain fluid \"around\")."),
                ),
                Some(Ok(made)) => {
                    // what conducts heat is the material of a part, not the fluid in it
                    for (s, part) in self.setup.solids.iter().filter_map(|s| Some((s, s.part_name()?))) {
                        let why = if made.is_fluid(part) {
                            format!("part \"{part}\" is the fluid itself, which conducts heat already: a solid is a part in or around it, or a thin wall on its surfaces")
                        } else if made.sheets.iter().any(|p| p == part) {
                            crate::inside::no_thickness(part)
                        } else {
                            continue;
                        };
                        v.push(CaseIssue::error(NodePath::new(&["solids", &s.name]), format!("solid \"{}\": {why}", s.name)).rule("solid.inside"));
                    }
                }
                None => {}
            }
        }
        v
    }

    /// Coefficients' own reference values and the reports they take their area from, and
    /// Frontal area reports.
    fn reference_issues(&self) -> Vec<CaseIssue> {
        let mut v = vec![];
        let statics = self.reports.iter().filter(|r| !r.needs_run()).count();
        for r in self.reports.iter() {
            let node = node_path(Kind::Report, &r.name);
            let auto = || {
                let mut a = r.clone();
                if let ReportKind::ForceCoefficient { reference_area, .. } | ReportKind::MomentCoefficient { reference_area, .. } = &mut a.kind {
                    *reference_area = RefArea::Auto;
                }
                json!({ "kind": Kind::Report, "name": r.name, "object": a })
            };
            if let Some(n) = r.area_report() {
                let why = match self.reports.by_name(n) {
                    None => Some("which does not exist"),
                    Some(o) if !matches!(o.kind, ReportKind::FrontalArea { .. }) => Some("which is not a Frontal area report"),
                    _ => None,
                };
                if let Some(why) = why {
                    v.push(
                        CaseIssue::warning(node.clone(), format!("report \"{}\" takes its reference area from report \"{n}\", {why}: it has no value", r.name))
                            .rule("report.reference_area_report")
                            .fix("Use the frontal area along X", "object.set", auto()),
                    );
                }
            }
            if let ReportKind::ForceCoefficient { reference_area, reference_speed, reference_density, .. } | ReportKind::MomentCoefficient { reference_area, reference_speed, reference_density, .. } = &r.kind {
                let bad = |x: &Option<f64>| x.is_some_and(|x| !(x > 0.0 && x.is_finite()));
                if matches!(reference_area, RefArea::Value(a) if !(*a > 0.0 && a.is_finite())) || bad(reference_speed) || bad(reference_density) {
                    v.push(CaseIssue::warning(node.clone(), format!("report \"{}\": a reference area, speed or density must be above zero", r.name)).rule("report.reference_not_positive"));
                }
            }
            if let Some(e) = display_problem(&self.reports, r) {
                let mut si = r.clone();
                si.display_unit = None;
                let shown = if r.unit().is_empty() { "as plain numbers".to_string() } else { format!("in {}", r.unit()) };
                v.push(
                    CaseIssue::warning(node.clone(), format!("{e}; they are shown {shown}"))
                        .rule("report.display_unit")
                        .fix(format!("Show them {shown}"), "object.set", json!({ "kind": Kind::Report, "name": r.name, "object": si })),
                );
            }
            if let ReportKind::Statistic { of, .. } = &r.kind {
                if self.reports.by_name(of).is_none() {
                    v.push(CaseIssue::warning(node.clone(), format!("report \"{}\" is a statistic of report \"{of}\", which does not exist: it has no value", r.name)).rule("report.statistic_of_missing"));
                }
            }
            if let Some(path) = crate::reports::report_loop(&self.reports, &r.name) {
                v.push(CaseIssue::warning(node.clone(), format!("report \"{}\" has no value: {}", r.name, crate::reports::describe_loop(&path))).rule("report.loop"));
            } else if let ReportKind::Expression { expression, unit, .. } = &r.kind {
                // a report or parameter it uses has gone, or changed its unit
                match crate::reports::expression_dim(&self.reports, &self.parameter_values(), &r.name, expression) {
                    Err(e) => v.push(CaseIssue::warning(node.clone(), format!("report \"{}\" has no value: {e}", r.name)).rule("report.expression")),
                    Ok(d) if fluidcraft_case::units::parse_unit(unit).map(|u| u.1) != Ok(d) => {
                        let mut fixed = r.clone();
                        if let ReportKind::Expression { unit, .. } = &mut fixed.kind {
                            unit.clear();
                        }
                        let now = fluidcraft_case::params::describe_dim(d);
                        v.push(
                            CaseIssue::warning(node.clone(), format!("report \"{}\" gives {now} now, not values in {}: what it uses has changed", r.name, if unit.is_empty() { "no unit" } else { unit }))
                                .rule("report.expression_unit")
                                .fix(format!("Take {now}"), "object.set", json!({ "kind": Kind::Report, "name": r.name, "object": fixed })),
                        );
                    }
                    Ok(_) => {}
                }
            }
            if let ReportKind::FrontalArea { normal } = r.kind {
                if normal.iter().all(|c| *c == 0.0) {
                    v.push(CaseIssue::warning(node, format!("report \"{}\": the direction to look along is zero; give X, Y or Z", r.name)).rule("report.normal_zero"));
                }
            }
        }
        if statics > MAX_STATIC_REPORTS {
            v.push(CaseIssue::warning(NodePath::from("reports"), format!("{statics} Frontal area reports: coefficients can take their area from the first {MAX_STATIC_REPORTS} only")).rule("report.too_many_frontal_areas"));
        }
        v
    }

    /// Reports on named surfaces: a pattern should match a surface the solver gives loads on
    /// (the parts' surfaces; with the finite-volume solver also the domain's, and on an imported
    /// mesh that mesh's), and a sample carries only so many of them. `synced` is this case with
    /// its setup brought up to date.
    fn surface_report_issues(&self, synced: &Case) -> Vec<CaseIssue> {
        let mut v = vec![];
        // frontal areas are taken on the part's own surfaces
        let on_surfaces: Vec<&Report> = self.reports.iter().filter(|r| r.surface_load().is_some() || (!r.needs_run() && !r.surfaces.is_empty())).collect();
        if on_surfaces.is_empty() {
            return v;
        }
        let (parts, loads) = (synced.part_surfaces(), synced.load_surfaces());
        // the lattice solver gives loads on the parts' walls only; the domain's patches are the finite-volume mesh's
        let known = if matches!(self.solver.method, SolverMethod::Lbm { .. }) { parts.clone() } else { synced.report_surfaces() };
        for r in &on_surfaces {
            let (known, own) = if r.needs_run() { (&known, &loads) } else { (&parts, &parts) };
            let (whose, hint) = if r.needs_run() && synced.known_mesh_file_surfaces().is_some() {
                (
                    "the mesh's walls",
                    "On an imported mesh a surface has the name it has in the file; * stands for any run of characters, so wing* is every surface whose name starts with \"wing\".",
                )
            } else {
                ("the part's surfaces", "Name surfaces as <part>/<surface>; * stands for any run of characters, so Part/* is every surface of the part \"Part\".")
            };
            for p in r.surfaces.iter().filter(|p| !known.iter().any(|k| surface_matches(p, k))) {
                let some = if own.is_empty() {
                    String::new()
                } else {
                    let shown: Vec<&str> = own.iter().take(6).map(String::as_str).collect();
                    format!(" ({whose} are {}{})", shown.join(", "), if own.len() > 6 { ", …" } else { "" })
                };
                v.push(
                    CaseIssue::warning(node_path(Kind::Report, &r.name), format!("report \"{}\": no surface of the case is called \"{p}\"{some}", r.name))
                        .rule("report.surface_unknown")
                        .hint(hint),
                );
            }
        }
        let n = distinct_surface_loads(&self.reports).len();
        if n > MAX_SURFACE_REPORTS {
            v.push(
                CaseIssue::warning(
                    NodePath::from("reports"),
                    format!("{n} reports on named surfaces measure different loads; a run computes the first {MAX_SURFACE_REPORTS}, and the others have no value"),
                )
                .rule("report.too_many_surface_reports"),
            );
        }
        v
    }

    /// What the fluid of a run of this case on the lattice Boltzmann solver carries: heat, gases and what else its physics has.
    /// (Without what its boundaries bring, which the run itself works out.)
    pub fn carried_on_lattice(&self) -> crate::carried::Carries {
        let physics = self.setup.regions.get(0).filter(|_| self.is_tunnel_region()).and_then(|r| self.setup.physics.by_name(&r.physics));
        let fluid = physics.and_then(|p| match &p.phases {
            fluidcraft_case::setup::Phases::Single { material } => self.setup.material(material),
            fluidcraft_case::setup::Phases::FreeSurface { .. } => None,
        });
        physics.map(|p| crate::carried::in_physics(p, fluid.as_ref())).unwrap_or_default()
    }

    /// Surface statistics and pressure drops: they need the finite-volume solver, parts to be
    /// taken on and names of parts the case has.
    fn stat_report_issues(&self) -> Vec<CaseIssue> {
        let mut v = vec![];
        let lbm = matches!(self.solver.method, SolverMethod::Lbm { .. });
        let on_lattice = if lbm { self.carried_on_lattice().at_points() } else { vec![] };
        let surfaces = self.report_surfaces();
        for r in self.reports.iter().filter(|r| r.solver_key().is_some()) {
            let node = node_path(Kind::Report, &r.name);
            if lbm && r.needs_finite_volume(&on_lattice) {
                // a force or moment on the parts' surfaces is the lattice solver's too; what it cannot give is the
                // split of that load (a value for each surface, the pressure's share or the friction's)
                let load = r.load_of().is_some() || matches!(r.kind, ReportKind::CentreOfPressure { .. });
                let fv = finite_volume(TimeScheme::Steady);
                let issue = if load {
                    let what = match (r.per_surface, r.part.is_total()) {
                        (true, true) => "a value for each surface".to_string(),
                        (true, false) => "a value for each surface and the pressure's or the friction's share alone".to_string(),
                        _ => "the pressure's or the friction's share alone".to_string(),
                    };
                    CaseIssue::warning(node.clone(), format!("report \"{}\" asks for {what}, which the lattice Boltzmann solver does not give: it gives the total force on the surfaces you tick, so it has no value until the finite-volume solver runs", r.name))
                        .rule("report.needs_finite_volume")
                        .fix("Use the finite-volume solver", "solver.set", json!({ "method": fv }))
                        .hint("To keep the lattice solver, switch Per surface off and make one report for each part you want the load on, with its surfaces ticked (\"Drag force: wheels\"): the lattice solver takes up to 8 of them")
                } else {
                    CaseIssue::warning(node.clone(), format!("report \"{}\" is taken on boundary faces and derived parts, which the lattice Boltzmann solver does not give: it needs the finite-volume solver and has no value until then", r.name))
                        .rule("report.needs_finite_volume")
                };
                v.push(issue);
            }
            match &r.kind {
                ReportKind::Surface { parts, .. } if parts.is_empty() => {
                    v.push(CaseIssue::warning(node.clone(), format!("report \"{}\" is taken on no part: pick boundaries or derived parts", r.name)).rule("report.no_parts"));
                }
                ReportKind::Volume { parts, .. } => {
                    let known = self.volume_part_choices();
                    if parts.is_empty() {
                        v.push(CaseIssue::warning(node.clone(), format!("report \"{}\" is taken on no part: pick one of {}", r.name, known.join(", "))).rule("report.no_parts"));
                    }
                    // (the free-surface solver calls its one region "Fluid")
                    let two_phase = self.setup.regions.get(0).and_then(|r| self.setup.physics.by_name(&r.physics)).is_some_and(|p| p.free_surface());
                    let is = |p: &str| known.iter().any(|k| k == p) || (two_phase && p == "Fluid");
                    for p in parts.iter().filter(|p| !is(p)) {
                        v.push(
                            CaseIssue::warning(node.clone(), format!("report \"{}\": the case has no region, solid or derived part with a volume called \"{p}\"", r.name))
                                .rule("report.part_unknown")
                                .hint(format!("It can be taken on {}, or on a derived part that holds cells: a box, a sphere, a cylinder or a threshold.", known.join(", "))),
                        );
                    }
                    continue;
                }
                ReportKind::PressureDrop { from, to, .. } => {
                    let (a, b) = self.pressure_drop_sides(from, to);
                    for (side, list, what) in [("from", a, "inlets"), ("to", b, "outlets")] {
                        if list.is_empty() {
                            v.push(
                                CaseIssue::warning(node.clone(), format!("report \"{}\" has no boundaries to take the pressure {side}: the case has no {what}; name boundaries in \"{side}\"", r.name))
                                    .rule("report.no_parts"),
                            );
                        }
                    }
                }
                _ => {}
            }
            for p in r.parts().into_iter().filter(|p| !self.is_report_part(p, &surfaces)) {
                v.push(
                    CaseIssue::warning(node.clone(), format!("report \"{}\": the case has no boundary, derived part or mesh surface called \"{p}\"", r.name))
                        .rule("report.part_unknown")
                        .hint("Name a boundary (Inlet, or <region>/<boundary>), a derived part, or a mesh surface (domain/x-; * stands for any run of characters)."),
                );
            }
            // a boundary of a mesh that is not in use, such as the wind tunnel's outlet on an imported one
            let elsewhere = |p: &str| self.setup.regions.iter().any(|g| g.boundaries.iter().any(|b| (b.name == p || format!("{}/{}", g.name, b.name) == p) && !self.on_mesh(b)));
            for p in r.parts().into_iter().filter(|p| !lbm && elsewhere(p)) {
                v.push(
                    CaseIssue::warning(node.clone(), format!("report \"{}\" is taken on \"{p}\", which the mesh in use does not have: it has no value on this mesh", r.name))
                        .rule("report.part_not_on_mesh")
                        .hint(format!("On this mesh it can be taken on {}.", self.report_part_choices().join(", "))),
                );
            }
        }
        v
    }

    /// What in the setup names surfaces that the mesh in use has not. The run stops at a structure, a periodic pair, an
    /// interface, a thin wall and an injector; it goes on without a word with a body that no water touches, a solid that
    /// no heat reaches and a noise source of which nothing is recorded. A mesh of blocks is the box round the parts, with
    /// none of them in it, and a mesh from a file has the surfaces the file has.
    fn surfaces_not_in_the_mesh(&self) -> Vec<CaseIssue> {
        let Some(m) = self.active_mesh().filter(|m| m.kind.fits(&self.solver.method)) else { return vec![] };
        let has: Vec<&str> = match &m.kind {
            MeshKind::Polyhedral { source: PolySource::Block { .. } } => fluidcraft_case::setup::DOMAIN_SURFACES.to_vec(),
            MeshKind::Polyhedral { source: PolySource::File { surfaces, .. } } if !surfaces.is_empty() => surfaces.iter().map(|s| s.name.as_str()).collect(),
            _ => return vec![],
        };
        // (a noise source may name all of a part, "<part>/*")
        let among = |list: &[&str], name: &str| list.iter().any(|x| fluidcraft_case::acoustics::names_surface(&[name.to_string()], x));
        // the automated mesh has the surfaces of the parts and of the domain
        let automated = self.meshes.iter().find(|m| matches!(m.kind, MeshKind::Polyhedral { source: PolySource::Automated { .. } }));
        let of_the_setup = self.setup.surfaces();
        let of_the_setup: Vec<&str> = of_the_setup.iter().map(String::as_str).collect();
        let mut v = vec![];
        for n in self.surface_users() {
            let gone: Vec<String> = n.surfaces.iter().filter(|s| !among(&has, s)).map(|s| format!("\"{s}\"")).collect();
            let then = match gone.len() {
                0 => continue,
                k if k == n.surfaces.len() => &n.all_gone,
                _ => match &n.some_gone {
                    Some(then) => then,
                    None => continue,
                },
            };
            let text = format!("mesh \"{}\" has no surface {}{then}", m.name, gone.join(", "));
            let i = if n.stops { CaseIssue::error(n.node, text) } else { CaseIssue::warning(n.node, text) }.rule(n.rule);
            v.push(match automated.filter(|_| n.surfaces.iter().all(|s| among(&of_the_setup, s))) {
                Some(a) => i.fix(format!("Use mesh \"{}\"", a.name), "solver.use_mesh", json!({ "mesh": a.name })),
                None => i.hint("Pick surfaces the mesh has: its panel lists them."),
            });
        }
        v
    }

    /// Everything of the setup that a run binds to surfaces of its mesh by their names, but for the boundaries
    /// (`mesh.surface_unmapped` is about those).
    fn surface_users(&self) -> Vec<SurfaceUser> {
        let s = &self.setup;
        let Some(r) = s.regions.get(0) else { return vec![] };
        let physics = s.physics.by_name(&r.physics);
        let stops = |node: NodePath, rule: &'static str, surfaces: Vec<String>, what: String| {
            let then = format!(", which {what}: the run would stop at it");
            SurfaceUser { node, rule, surfaces, stops: true, some_gone: Some(then.clone()), all_gone: then }
        };
        let mut v = vec![];
        for f in s.fsi.iter() {
            v.push(stops(NodePath::new(&["fsi", &f.name]), "fsi.surface_not_in_mesh", f.surfaces.clone(), format!("FSI \"{}\" moves", f.name)));
        }
        let pairs = r.periodic.iter().map(|p| ("periodic", "periodic pair", &p.name, &p.side_a, &p.side_b));
        let interfaces = r.interfaces.iter().map(|i| ("interfaces", "interface", &i.name, &i.side_a, &i.side_b));
        for (folder, what, name, a, b) in pairs.chain(interfaces) {
            let node = NodePath::new(&["regions", &r.name, folder, name]);
            v.push(stops(node, "periodic.surface_not_in_mesh", a.iter().chain(b).cloned().collect(), format!("{what} \"{name}\" joins")));
        }
        for i in s.injectors.iter().filter(|_| physics.is_some_and(|c| c.particles.is_some())) {
            let fluidcraft_case::particles::InjectorShape::Surface { boundary, .. } = &i.shape else { continue };
            let surfaces = r.boundaries.by_name(boundary).map_or_else(|| vec![boundary.clone()], |b| if b.surfaces.is_empty() { vec![b.name.clone()] } else { b.surfaces.clone() });
            let what = format!("injector \"{}\" releases from", i.name);
            v.push(SurfaceUser { some_gone: None, ..stops(NodePath::new(&["injectors", &i.name]), "injector.surface_not_in_mesh", surfaces, what) });
        }
        let goes_on = |node: NodePath, rule: &'static str, surfaces: Vec<String>, some_gone: Option<String>, all_gone: String| SurfaceUser {
            node,
            rule,
            surfaces,
            stops: false,
            some_gone,
            all_gone,
        };
        for b in s.solids.iter() {
            let node = NodePath::new(&["solids", &b.name]);
            let surfaces = b.interface_surfaces(s);
            v.push(match b.shape {
                fluidcraft_case::solid::SolidShape::ThinWall { .. } => stops(node, "solid.surface_not_in_mesh", surfaces, format!("thin wall \"{}\" covers", b.name)),
                fluidcraft_case::solid::SolidShape::Part { .. } => {
                    let there = format!(" of solid \"{}\": no heat goes between the solid and the flow there", b.name);
                    goes_on(
                        node,
                        "solid.surface_not_in_mesh",
                        surfaces,
                        Some(there),
                        format!(", which is all solid \"{}\" shares with the flow: no heat goes between the two", b.name),
                    )
                }
            });
        }
        // (a body moves in a free surface only: `body.motion_left_out` says so of the others)
        for b in s.bodies.iter().filter(|b| b.free() && physics.is_some_and(|c| c.free_surface())) {
            let there = format!(" of body \"{}\": the water does not touch the body there", b.name);
            let falls = format!(", which is all body \"{}\" has: the water does not touch the body, which falls as if there were none", b.name);
            v.push(goes_on(NodePath::new(&["bodies", &b.name]), "body.surface_not_in_mesh", b.surfaces.clone(), Some(there), falls));
        }
        for n in s.acoustics.iter().flat_map(|a| &a.sources) {
            let fluidcraft_case::acoustics::SourceShape::Walls { surfaces } = &n.shape else { continue };
            let there = format!(" of noise source \"{}\": the noise is that of the others", n.name);
            let none = format!(", which is all noise source \"{}\" has: nothing of it is recorded, and there is no noise to work out", n.name);
            v.push(goes_on(NodePath::new(&["acoustics", "sources", &n.name]), "acoustics.surface_not_in_mesh", surfaces.clone(), Some(there), none));
        }
        v
    }

    /// The surfaces of the case's imported meshes as they were last read (not the empty front
    /// and back of a 2D mesh), which boundaries may list.
    pub fn imported_surfaces(&self) -> Vec<String> {
        let mut v: Vec<String> = vec![];
        for m in self.meshes.iter() {
            if let MeshKind::Polyhedral { source: PolySource::File { surfaces, .. } } = &m.kind {
                for s in surfaces.iter().filter(|s| s.kind != "empty") {
                    if !v.contains(&s.name) {
                        v.push(s.name.clone());
                    }
                }
            }
        }
        v
    }

    /// A report as the case keeps it, with what it takes from other reports filled in: a
    /// statistic's unit is that of the report it is taken of, an expression's that of what it
    /// works out. Refused when it is taken of a report the case does not have, or of itself
    /// (through others or not), and when an expression does not work out (a name the case does
    /// not have, units that do not fit, a given unit of another kind).
    pub fn complete_report(&self, r: &mut Report) -> Result<(), String> {
        if let ReportKind::Expression { expression, unit, .. } = &r.kind {
            let (expression, given) = (expression.clone(), unit.trim().to_string());
            // with it as it will be, for the names it may use and for loops
            let mut with = self.reports.clone();
            match with.find(&r.name) {
                Some(i) => *with.get_mut(i).expect("found") = r.clone(),
                None => with.0.push(r.clone()),
            }
            let dim = crate::reports::expression_dim(&with, &self.parameter_values(), &r.name, &expression).map_err(|e| format!("report \"{}\": {e}", r.name))?;
            let si = crate::reports::unit_text(dim);
            if !given.is_empty() && given != si {
                let (_, d) = fluidcraft_case::units::parse_unit(&given).map_err(|e| format!("report \"{}\": the unit \"{given}\": {e}", r.name))?;
                if d != dim {
                    use fluidcraft_case::params::describe_dim;
                    return Err(format!("report \"{}\": the expression gives {}, not {} (\"{given}\"); leave the unit out to take the expression's", r.name, describe_dim(dim), describe_dim(d)));
                }
                // the same kind in another size: shown in it
                if r.display_unit.is_none() {
                    r.display_unit = Some(given);
                }
            }
            if let ReportKind::Expression { unit, .. } = &mut r.kind {
                *unit = si;
            }
        }
        if let ReportKind::Statistic { of, unit, .. } = &mut r.kind {
            let Some(o) = self.reports.by_name(of).filter(|o| o.name != r.name) else {
                let names: Vec<String> = self.reports.iter().filter(|o| o.name != r.name).map(|o| format!("\"{}\"", o.name)).collect();
                return Err(format!("report \"{}\" is a statistic of \"{of}\", which is not a report of the case{}", r.name, if names.is_empty() { String::new() } else { format!(" (its reports are {})", names.join(", ")) }));
            };
            *unit = o.unit().into_owned();
        }
        let mut with = self.reports.clone();
        match with.find(&r.name) {
            Some(i) => *with.get_mut(i).expect("found") = r.clone(),
            None => with.0.push(r.clone()),
        }
        if let Some(path) = crate::reports::report_loop(&with, &r.name) {
            return Err(format!("report \"{}\" cannot be computed: {}", r.name, crate::reports::describe_loop(&path)));
        }
        Ok(())
    }

    /// The case's reports as runs, tables and plots evaluate them: each expression report with
    /// the values of the parameters it uses (a report of the same name wins over a parameter),
    /// and each probe on a point part with where that is.
    pub fn reports_with_parameters(&self) -> ObjectList<Report> {
        let mut list = self.with_breakdowns(&self.reports);
        for r in &mut list.0 {
            if let ReportKind::Probe { at, at_part: Some(part), .. } = &mut r.kind {
                if let Some(fluidcraft_case::scene::PartShape::Point { at: here }) = self.derived_parts.by_name(part).map(|p| &p.shape) {
                    *at = *here;
                }
            }
        }
        if list.iter().any(|r| matches!(r.kind, ReportKind::Expression { .. })) {
            let values = self.parameter_values();
            for r in &mut list.0 {
                if let ReportKind::Expression { expression, parameters, .. } = &mut r.kind {
                    *parameters = fluidcraft_case::params::references(expression)
                        .into_iter()
                        .filter(|n| self.reports.find(n).is_none())
                        .filter_map(|n| match values.get(&n) {
                            Some(Ok(q)) => Some((n, *q)),
                            _ => None,
                        })
                        .collect();
                }
            }
        }
        list
    }

    /// Whether a Surface statistic or Pressure drop report can be taken on `name`: a boundary
    /// (by its name or as `<region>/<boundary>`), a derived part, or a mesh surface of
    /// `surfaces` ([`Case::report_surfaces`]) that it names or matches.
    pub fn is_report_part(&self, name: &str, surfaces: &[String]) -> bool {
        self.derived_parts.find(name).is_some()
            || self.setup.regions.iter().any(|r| r.boundaries.iter().any(|b| b.name == name || format!("{}/{}", r.name, b.name) == name))
            || surfaces.iter().any(|s| surface_matches(name, s))
    }

    /// The boundaries a pressure drop takes the pressure from and to: `from` and `to`, or
    /// where they are empty the inlets and the outlets of the mesh the solver runs on
    /// ([`Case::boundary_ref`]).
    pub fn pressure_drop_sides(&self, from: &[String], to: &[String]) -> (Vec<String>, Vec<String>) {
        use fluidcraft_case::setup::BoundaryKind as B;
        let of = |pick: &dyn Fn(&B) -> bool| -> Vec<String> {
            self.setup.regions.iter().flat_map(|r| r.boundaries.iter().filter(|b| pick(&b.kind) && self.on_mesh(b)).map(move |b| self.boundary_ref(&r.name, &b.name))).collect()
        };
        let from = if from.is_empty() { of(&|k| k.lets_flow_in() || matches!(k, B::WaveInlet)) } else { from.to_vec() };
        let to = if to.is_empty() { of(&|k| matches!(k, B::Outlet { .. } | B::Outflow { .. } | B::CalmSea { .. })) } else { to.to_vec() };
        (from, to)
    }

    /// Whether report `r` can have a value as far as its boundaries go: a pressure drop needs some on
    /// both sides, which a closed tank has not.
    pub fn has_its_sides(&self, r: &Report) -> bool {
        match &r.kind {
            ReportKind::PressureDrop { from, to, .. } => {
                let (from, to) = self.pressure_drop_sides(from, to);
                !from.is_empty() && !to.is_empty()
            }
            _ => true,
        }
    }

    /// How a report names boundary `boundary` of region `region`: by its name, or as
    /// `<region>/<boundary>` when another region has a boundary of that name.
    pub fn boundary_ref(&self, region: &str, boundary: &str) -> String {
        let n = self.setup.regions.iter().filter(|r| r.boundaries.by_name(boundary).is_some()).count();
        if n > 1 {
            format!("{region}/{boundary}")
        } else {
            boundary.to_string()
        }
    }

    /// What a Surface statistic or Pressure drop report can be taken on, as pickers list it:
    /// every boundary ([`Case::boundary_ref`]) and every derived part that is a surface.
    pub fn report_part_choices(&self) -> Vec<String> {
        let mut v: Vec<String> =
            self.setup.regions.iter().flat_map(|r| r.boundaries.iter().filter(|b| self.on_mesh(b)).map(move |b| self.boundary_ref(&r.name, &b.name))).collect();
        v.extend(self.derived_parts.iter().filter(|p| p.shape.is_surface()).map(|p| p.name.clone()));
        v
    }

    /// What a Volume report can be taken on, as pickers list it: every region, every solid that
    /// conducts heat in a mesh of its own (a thin wall has none), and every derived part that selects
    /// cells (a box, a sphere, a cylinder or a threshold).
    pub fn volume_part_choices(&self) -> Vec<String> {
        let mut v: Vec<String> = self.setup.regions.iter().map(|r| r.name.clone()).collect();
        v.extend(self.setup.solids.iter().filter(|s| s.part_name().is_some()).map(|s| s.name.clone()));
        v.extend(self.derived_parts.iter().filter(|p| p.shape.is_solid() || matches!(p.shape, fluidcraft_case::scene::PartShape::Threshold { .. })).map(|p| p.name.clone()));
        v
    }

    /// Point the Surface statistic and Pressure drop reports on boundary `old` of region
    /// `region` at its new name `new` (by its name or as `<region>/<boundary>`), or with
    /// `boundary` None, those on the boundaries of region `old` at the region's new name.
    pub fn rename_report_parts(&mut self, region: &str, boundary: Option<&str>, new: &str) {
        let regions = &self.setup.regions;
        // and the XY plots on it
        let plots = self.monitors.0.iter_mut().flat_map(|m| m.xy.iter_mut().flat_map(|x| x.parts.iter_mut()).chain(m.histogram.iter_mut().flat_map(|h| h.parts.iter_mut())));
        for p in self.reports.0.iter_mut().flat_map(|r| r.parts_mut()).chain(plots) {
            match boundary {
                Some(old) if p.as_str() == old => *p = new.to_string(),
                Some(old) if *p == format!("{region}/{old}") => *p = format!("{region}/{new}"),
                None => {
                    if let Some(rest) = p.strip_prefix(&format!("{region}/")) {
                        if regions.by_name(new).is_some_and(|reg| reg.boundaries.by_name(rest).is_some()) {
                            *p = format!("{new}/{rest}");
                        }
                    }
                }
                _ => {}
            }
        }
    }

    /// Point the Volume reports and histograms on the region or solid `old` at its new name.
    fn rename_volume(&mut self, old: &str, new: &str) {
        let reports = self.reports.0.iter_mut().filter_map(|r| if let ReportKind::Volume { parts, .. } = &mut r.kind { Some(parts) } else { None });
        let plots = self.monitors.0.iter_mut().filter_map(|m| m.histogram.as_mut().map(|h| &mut h.parts));
        for p in reports.chain(plots).flatten().filter(|p| *p == old) {
            *p = new.to_string();
        }
    }

    /// The parts' named surfaces, "Part/surface".
    pub fn part_surfaces(&self) -> Vec<String> {
        self.setup.parts.iter().flat_map(|p| p.surfaces.iter().map(move |s| format!("{}/{s}", p.name))).collect()
    }

    /// The surfaces a force or a moment can be taken on, as lists offer them: the parts' named
    /// surfaces, or the walls of the imported mesh the solver runs on.
    pub fn load_surfaces(&self) -> Vec<String> {
        match self.known_mesh_file_surfaces() {
            Some(f) => f.iter().filter(|s| self.is_wall(s)).map(|s| s.name.clone()).collect(),
            None => self.part_surfaces(),
        }
    }

    /// The names a report on named surfaces can match, as the finite-volume mesh names its
    /// patches: the parts' surfaces and the domain's, or those of an imported mesh's file, then the
    /// surfaces the boundaries on that mesh list and, with an imported one, the boundaries' own names.
    pub fn report_surfaces(&self) -> Vec<String> {
        let imported = self.mesh_file_surfaces().is_some();
        let mut known = match self.known_mesh_file_surfaces() {
            // (the front and back of a 2D mesh hold no flow)
            Some(f) => f.iter().filter(|s| s.kind != "empty").map(|s| s.name.clone()).collect(),
            None => self.setup.surfaces(),
        };
        for b in self.setup.regions.iter().flat_map(|r| r.boundaries.iter()).filter(|b| self.on_mesh(b)) {
            if imported {
                known.push(b.name.clone());
            }
            known.extend(b.surfaces.iter().cloned());
        }
        // the setup and the boundaries both name the part's surfaces: each name once, so that a
        // pattern such as `Part/*` counts the surfaces and not the lists
        let mut seen = std::collections::HashSet::new();
        known.retain(|k| seen.insert(k.clone()));
        known
    }

    /// The surfaces a report with `per_surface` gives a value for besides its total, as the
    /// finite-volume mesh names them: those of [`Case::report_surfaces`] its `surfaces` match (the
    /// whole part's when it names none: its own surfaces, and the tunnel's sides only when the
    /// case has no other), or for a surface statistic each of its parts, a pattern with
    /// `*` giving the surfaces it matches. Empty when the report is not one that can be
    /// broken down, or has fewer than two surfaces.
    pub fn breakdown_surfaces(&self, r: &Report) -> Vec<String> {
        if !r.per_surface {
            return vec![];
        }
        let known = self.report_surfaces();
        let mut v: Vec<String> = vec![];
        let mut push = |n: String| {
            if !v.contains(&n) {
                v.push(n);
            }
        };
        match &r.kind {
            ReportKind::Force { .. } | ReportKind::ForceCoefficient { .. } | ReportKind::Moment { .. } | ReportKind::MomentCoefficient { .. } | ReportKind::CentreOfPressure { .. } => {
                // an imported mesh has its loads on its walls
                let known = if self.known_mesh_file_surfaces().is_some() { self.load_surfaces() } else { known };
                // naming none is the whole part: its own surfaces, not the tunnel's sides (the
                // solver's total leaves them out), unless the case has no others
                let sides_count = !known.iter().any(|k| !k.starts_with("domain/"));
                for k in known.iter().filter(|k| if r.surfaces.is_empty() { sides_count || !k.starts_with("domain/") } else { r.surfaces.iter().any(|p| surface_matches(p, k)) }) {
                    push(k.clone());
                }
            }
            ReportKind::Surface { parts, .. } => {
                for p in parts {
                    if p.contains('*') {
                        known.iter().filter(|k| surface_matches(p, k)).for_each(|k| push(k.clone()));
                    } else {
                        push(p.clone());
                    }
                }
            }
            _ => {}
        }
        if v.len() < 2 {
            vec![]
        } else {
            v
        }
    }

    /// `reports` with each report that has `per_surface` followed by one report for each of its
    /// surfaces ([`Case::breakdown_surfaces`]), named "Drag force: Hull/Deck" and taken on that
    /// surface alone: the reports a run records and tables and plots list. The case keeps the
    /// reports it was given.
    pub fn with_breakdowns(&self, reports: &ObjectList<Report>) -> ObjectList<Report> {
        let mut out = vec![];
        for r in reports.iter() {
            out.push(r.clone());
            for surface in self.breakdown_surfaces(r) {
                let mut b = r.clone();
                b.name = format!("{}: {surface}", r.name);
                match &mut b.kind {
                    ReportKind::Surface { parts, .. } => *parts = vec![surface],
                    _ => b.surfaces = vec![surface],
                }
                out.push(b);
            }
        }
        ObjectList(out)
    }

    /// Point the reports and the setup's boundaries on named surfaces of part `old` at its new
    /// name: `old/…` becomes `new/…`. For a part that was renamed.
    pub fn rename_part_surfaces(&mut self, old: &str, new: &str) {
        let (old, new) = (format!("{old}/"), format!("{new}/"));
        let boundaries = self.setup.every_boundary_mut().map(|b| &mut b.surfaces);
        for list in self.reports.0.iter_mut().map(|r| &mut r.surfaces).chain(boundaries) {
            for p in list.iter_mut().filter(|p| p.starts_with(&old)) {
                *p = format!("{new}{}", &p[old.len()..]);
            }
        }
        // surface statistics and XY plots on the part's mesh surfaces
        let plots = self.monitors.0.iter_mut().flat_map(|m| m.xy.iter_mut().flat_map(|x| x.parts.iter_mut()).chain(m.histogram.iter_mut().flat_map(|h| h.parts.iter_mut())));
        for p in self.reports.0.iter_mut().flat_map(|r| r.parts_mut()).chain(plots).filter(|p| p.starts_with(&old)) {
            *p = format!("{new}{}", &p[old.len()..]);
        }
    }

    /// Follow a part, boundary, region or solid of the setup renamed from `old` to `new` everywhere
    /// outside the setup that names it (the setup's own references follow its rename,
    /// `fluidcraft_api::setupedit::rename`): reports, scenes and tables on its surfaces (a part's
    /// `old/…`, and on a lattice the part itself; a boundary by its name, as an imported mesh
    /// names its surfaces), the parameter study's variables (`old/…`), the automated meshes'
    /// surface controls, and the numbers bound to parameters and the accepted deviations at its
    /// tree node and below. `region` is a boundary's. Surface statistics, pressure drops and XY
    /// plots on a part's surfaces, on a boundary (by its name or as `<region>/<boundary>`) or on
    /// a region's boundaries follow too, and so do volume reports and histograms on a region or a
    /// solid, and field scenes that draw a physics zone. Derived parts name no part, boundary or
    /// region; plots of reports follow reports, which keep their names.
    pub fn follow_setup_rename(&mut self, kind: fluidcraft_case::setup::SetupKind, region: Option<&str>, old: &str, new: &str) {
        use fluidcraft_case::setup::SetupKind;
        if old == new {
            return;
        }
        let (op, np) = (format!("{old}/"), format!("{new}/"));
        // what a name becomes: a part's surfaces `old/…` (and the part itself, as a lattice
        // names its surfaces), a boundary itself
        let to = |n: &str| -> Option<String> {
            match kind {
                SetupKind::Part => n.strip_prefix(&op).map(|rest| format!("{np}{rest}")).or_else(|| (n == old).then(|| new.to_string())),
                SetupKind::Boundary => (n == old).then(|| new.to_string()),
                _ => None,
            }
        };
        if matches!(kind, SetupKind::Part | SetupKind::Boundary) {
            for r in self.reports.0.iter_mut() {
                for x in r.surfaces.iter_mut() {
                    if let Some(m) = to(x) {
                        *x = m;
                    }
                }
            }
            for sc in self.scenes.0.iter_mut() {
                if let SceneKind::Field(f) = &mut sc.kind {
                    f.rename_surfaces(&to);
                }
            }
            for x in self.tables.0.iter_mut().filter_map(|t| t.extraction_mut()).flat_map(|x| x.parts.iter_mut()) {
                if let Some(m) = to(x) {
                    *x = m;
                }
            }
        }
        // a scene draws a zone by its name alone, which stands for anything else that has it
        if kind == SetupKind::Zone {
            let s = &self.setup;
            let other = self.derived_parts.find(old).is_some()
                || s.parts.by_name(old).is_some()
                || self.tunnel.parts.iter().any(|p| p.name == old)
                || s.regions.iter().any(|r| r.boundaries.by_name(old).is_some() || r.zones.by_name(old).is_some());
            for sc in self.scenes.0.iter_mut().filter(|_| !other) {
                if let SceneKind::Field(f) = &mut sc.kind {
                    f.rename_surface(old, new);
                }
            }
        }
        // surface statistics, pressure drops and XY plots
        match kind {
            SetupKind::Part => {
                let plots = self.monitors.0.iter_mut().flat_map(|m| m.xy.iter_mut().flat_map(|x| x.parts.iter_mut()).chain(m.histogram.iter_mut().flat_map(|h| h.parts.iter_mut())));
                for x in self.reports.0.iter_mut().flat_map(|r| r.parts_mut()).chain(plots) {
                    if let Some(rest) = x.strip_prefix(&op) {
                        *x = format!("{np}{rest}");
                    }
                }
            }
            SetupKind::Boundary => self.rename_report_parts(region.unwrap_or_default(), Some(old), new),
            SetupKind::Region => {
                self.rename_report_parts(old, None, new);
                self.rename_volume(old, new);
            }
            SetupKind::Solid => self.rename_volume(old, new),
            _ => {}
        }
        if kind == SetupKind::Part {
            for v in self.study.variables.iter_mut() {
                if let Some(rest) = v.target.strip_prefix(&op) {
                    v.target = format!("{np}{rest}");
                }
            }
            for m in self.meshes.0.iter_mut() {
                if let MeshKind::Polyhedral { source: PolySource::Automated { controls, .. } } = &mut m.kind {
                    for x in controls.surfaces.iter_mut().flat_map(|c| c.surfaces.iter_mut()) {
                        if let Some(rest) = x.strip_prefix(&op) {
                            *x = format!("{np}{rest}");
                        }
                    }
                }
            }
        }
        if kind == SetupKind::Frame {
            // a part placed in the frame, and field functions that name it in quotes
            for p in self.tunnel.parts.iter_mut() {
                if p.placement.frame.as_deref() == Some(old) {
                    p.placement.frame = Some(new.to_string());
                }
            }
            let (q_old, q_new) = (format!("\"{old}\""), format!("\"{new}\""));
            for f in self.field_functions.0.iter_mut().filter(|f| f.expression.contains(&q_old)) {
                f.expression = f.expression.replace(&q_old, &q_new);
            }
        }
        // the object's tree nodes: a part is `geometry/<part>` (a wind tunnel's also
        // `geometry/parts/<part>`), a boundary `regions/<region>/<boundary>`, a region
        // `regions/<region>`
        let nodes: Vec<(String, String)> = match kind {
            SetupKind::Part => vec![(format!("geometry/{old}"), format!("geometry/{new}")), (format!("geometry/parts/{old}"), format!("geometry/parts/{new}"))],
            SetupKind::Boundary => region.map(|r| vec![(format!("regions/{r}/{old}"), format!("regions/{r}/{new}"))]).unwrap_or_default(),
            SetupKind::Region => vec![(format!("regions/{old}"), format!("regions/{new}"))],
            _ => vec![],
        };
        for (o, n) in &nodes {
            self.follow_binding_nodes(o, n);
            for a in self.accepted.iter_mut() {
                if a.node.0 == *o {
                    a.node = NodePath(n.clone());
                } else if let Some(rest) = a.node.0.strip_prefix(o.as_str()).filter(|r| r.starts_with('/')) {
                    a.node = NodePath(format!("{n}{rest}"));
                }
            }
        }
    }

    /// Point the reports, the setup's boundaries and the tables on surface `old` (`Part/surface`)
    /// at `new`.
    pub fn rename_surface(&mut self, old: &str, new: &str) {
        let boundaries = self.setup.every_boundary_mut().map(|b| &mut b.surfaces);
        let tables = self.tables.0.iter_mut().filter_map(|t| t.extraction_mut()).map(|x| &mut x.parts);
        for list in self.reports.0.iter_mut().map(|r| &mut r.surfaces).chain(boundaries).chain(tables) {
            for p in list.iter_mut().filter(|p| p.as_str() == old) {
                *p = new.to_string();
            }
        }
        let plots = self.monitors.0.iter_mut().filter_map(|m| m.xy.as_mut()).flat_map(|x| x.parts.iter_mut());
        for p in self.reports.0.iter_mut().flat_map(|r| r.parts_mut()).chain(plots).filter(|p| p.as_str() == old) {
            *p = new.to_string();
        }
    }

    /// Rename object `i` of `kind`, and every reference to it. Returns the new name.
    pub fn rename(&mut self, kind: Kind, i: usize, new: &str) -> Result<String, String> {
        fn go<T: Named + Clone>(l: &mut ObjectList<T>, i: usize, new: &str) -> Result<(String, String), String> {
            let n = l.check_name(i, new)?;
            let o = l.get_mut(i).ok_or("no such object")?;
            let old = o.name().to_string();
            o.set_name(n.clone());
            Ok((old, n))
        }
        let (old, n) = match kind {
            Kind::Mesh => go(&mut self.meshes, i, new)?,
            Kind::Stop => go(&mut self.stopping, i, new)?,
            Kind::Report => go(&mut self.reports, i, new)?,
            Kind::Monitor => go(&mut self.monitors, i, new)?,
            Kind::Scene => go(&mut self.scenes, i, new)?,
            Kind::FieldFunction => go(&mut self.field_functions, i, new)?,
            Kind::DerivedPart => go(&mut self.derived_parts, i, new)?,
            Kind::Parameter => go(&mut self.parameters, i, &fluidcraft_case::params::check_name(new)?)?,
            Kind::Table => go(&mut self.tables, i, new)?,
        };
        // numbers of the object that follow parameters stay bound
        self.follow_binding_nodes(&node_path(kind, &old).0, &node_path(kind, &n).0);
        match kind {
            Kind::Mesh => {
                if self.solver.mesh == old {
                    self.solver.mesh = n.clone();
                }
                for s in &mut self.scenes.0 {
                    if let SceneKind::Mesh { mesh, also } = &mut s.kind {
                        for m in std::iter::once(mesh).chain(also.iter_mut()) {
                            if *m == old {
                                *m = n.clone();
                            }
                        }
                    }
                }
            }
            Kind::Report => {
                for m in &mut self.monitors.0 {
                    for r in &mut m.reports {
                        if *r == old {
                            *r = n.clone();
                        }
                    }
                    // the series' line follows its report
                    if let Some(st) = m.style.series.remove(&old) {
                        m.style.series.insert(n.clone(), st);
                    }
                }
                // a criterion named after what it watches gets the new name in its own
                let after_it: Vec<usize> = (0..self.stopping.0.len())
                    .filter(|&i| {
                        let c = &self.stopping.0[i];
                        c.kind.report().is_some_and(|r| *r == old) && c.name == c.kind.default_name()
                    })
                    .collect();
                for c in &mut self.stopping.0 {
                    if let Some(report) = c.kind.report_mut().filter(|r| **r == old) {
                        *report = n.clone();
                    }
                }
                for i in after_it {
                    // (another may have that name already)
                    let _ = self.rename(Kind::Stop, i, &self.stopping.0[i].kind.default_name());
                }
                // statistics and expressions of it
                for r in &mut self.reports.0 {
                    match &mut r.kind {
                        ReportKind::Statistic { of, .. } if *of == old => *of = n.clone(),
                        ReportKind::Expression { expression, .. } => *expression = fluidcraft_case::params::rename_reference(expression, &old, &n),
                        _ => {}
                    }
                }
                // coefficients that take their reference area from it
                for r in &mut self.reports.0 {
                    if let ReportKind::ForceCoefficient { reference_area: RefArea::Report { report }, .. } | ReportKind::MomentCoefficient { reference_area: RefArea::Report { report }, .. } = &mut r.kind {
                        if *report == old {
                            *report = n.clone();
                        }
                    }
                }
            }
            Kind::FieldFunction => {
                for s in &mut self.scenes.0 {
                    if let SceneKind::Field(f) = &mut s.kind {
                        f.rename_field(&old, &n);
                    }
                }
                for f in &mut self.field_functions.0 {
                    f.rename_reference(&old, &n);
                }
                for p in &mut self.derived_parts.0 {
                    p.rename_field(&old, &n);
                }
                for t in &mut self.tables.0 {
                    t.rename_field(&old, &n);
                }
                for r in &mut self.reports.0 {
                    if let ReportKind::Surface { field, .. } = &mut r.kind {
                        if field.name == old {
                            field.name = n.clone();
                        }
                    }
                }
                for f in self.monitors.0.iter_mut().filter_map(|m| m.xy.as_mut()).flat_map(|x| x.fields.iter_mut()).filter(|f| f.name == old) {
                    f.name = n.clone();
                }
                for h in self.monitors.0.iter_mut().filter_map(|m| m.histogram.as_mut()).filter(|h| h.field.name == old) {
                    h.field.name = n.clone();
                }
                for r in &mut self.reports.0 {
                    match &mut r.kind {
                        ReportKind::Volume { field, .. } | ReportKind::Probe { field: Some(field), .. } if field.name == old => field.name = n.clone(),
                        _ => {}
                    }
                }
            }
            Kind::DerivedPart => {
                for s in &mut self.scenes.0 {
                    if let SceneKind::Field(f) = &mut s.kind {
                        f.rename_surface(&old, &n);
                    }
                }
                for t in &mut self.tables.0 {
                    t.rename_part(&old, &n);
                }
                let plots = self.monitors.0.iter_mut().flat_map(|m| m.xy.iter_mut().flat_map(|x| x.parts.iter_mut()).chain(m.histogram.iter_mut().flat_map(|h| h.parts.iter_mut())));
                for p in self.reports.0.iter_mut().flat_map(|r| r.parts_mut()).chain(plots).filter(|p| **p == old) {
                    *p = n.clone();
                }
            }
            Kind::Table => {
                for m in &mut self.monitors.0 {
                    for t in m.tables.iter_mut().filter(|t| t.table == old) {
                        t.table = n.clone();
                    }
                }
                // boundaries that follow the table or read a profile from it
                for b in self.setup.every_boundary_mut() {
                    b.rename_table(&old, &n);
                }
            }
            Kind::Parameter => {
                use fluidcraft_case::params::rename_reference;
                for p in &mut self.parameters.0 {
                    p.expression = rename_reference(&p.expression, &old, &n);
                }
                for b in &mut self.bindings {
                    b.expression = rename_reference(&b.expression, &old, &n);
                }
                for f in self.setup.regions.0.iter_mut().flat_map(|r| r.boundaries.0.iter_mut()).flat_map(|b| b.functions.iter_mut()) {
                    f.rename_reference(&old, &n);
                }
                for r in &mut self.reports.0 {
                    if let ReportKind::Expression { expression, .. } = &mut r.kind {
                        *expression = rename_reference(expression, &old, &n);
                    }
                }
            }
            _ => {}
        }
        Ok(n)
    }

    /// Delete object `i` of `kind`. References to a deleted report are dropped from plots;
    /// criteria watching it stay and show up in [`Case::check`]. Its numbers that followed
    /// parameters are unbound.
    pub fn remove(&mut self, kind: Kind, i: usize) -> bool {
        if let Some(name) = self.name_of(kind, i).map(str::to_string) {
            self.drop_bindings_under(&node_path(kind, &name).0);
        }
        match kind {
            Kind::Mesh => self.meshes.remove(i).is_some(),
            Kind::Stop => self.stopping.remove(i).is_some(),
            Kind::Report => match self.reports.remove(i) {
                Some(r) => {
                    for m in &mut self.monitors.0 {
                        m.reports.retain(|x| *x != r.name);
                    }
                    true
                }
                None => false,
            },
            Kind::Monitor => self.monitors.remove(i).is_some(),
            Kind::Scene => self.scenes.remove(i).is_some(),
            Kind::FieldFunction => self.field_functions.remove(i).is_some(),
            Kind::DerivedPart => self.derived_parts.remove(i).is_some(),
            Kind::Parameter => self.parameters.remove(i).is_some(),
            Kind::Table => match self.tables.remove(i) {
                Some(t) => {
                    for m in &mut self.monitors.0 {
                        m.tables.retain(|x| x.table != t.name);
                    }
                    true
                }
                None => false,
            },
        }
    }

    pub fn duplicate(&mut self, kind: Kind, i: usize) -> Option<usize> {
        match kind {
            Kind::Mesh => self.meshes.duplicate(i),
            Kind::Stop => self.stopping.duplicate(i),
            Kind::Report => self.reports.duplicate(i),
            Kind::Monitor => self.monitors.duplicate(i),
            Kind::Scene => self.scenes.duplicate(i),
            Kind::FieldFunction => self.field_functions.duplicate(i),
            Kind::DerivedPart => self.derived_parts.duplicate(i),
            Kind::Table => {
                let j = self.tables.duplicate(i)?;
                let t = self.tables.get_mut(j)?;
                if t.extract.is_none() {
                    t.file = std::path::PathBuf::from("tables").join(format!("{}.csv", fluidcraft_case::table::file_stem(&t.name)));
                }
                Some(j)
            }
            // "U_copy", so the copy can be written bare in expressions too
            Kind::Parameter => {
                let mut c = self.parameters.get(i)?.clone();
                let base = format!("{}_copy", c.name);
                c.name = (1..).map(|k| if k == 1 { base.clone() } else { format!("{base}{k}") }).find(|n| self.parameters.find(n).is_none()).unwrap_or(base);
                self.parameters.0.insert(i + 1, c);
                Some(i + 1)
            }
        }
    }

    pub fn shift(&mut self, kind: Kind, i: usize, by: isize) -> Option<usize> {
        match kind {
            Kind::Mesh => self.meshes.shift(i, by),
            Kind::Stop => self.stopping.shift(i, by),
            Kind::Report => self.reports.shift(i, by),
            Kind::Monitor => self.monitors.shift(i, by),
            Kind::Scene => self.scenes.shift(i, by),
            Kind::FieldFunction => self.field_functions.shift(i, by),
            Kind::DerivedPart => self.derived_parts.shift(i, by),
            Kind::Parameter => self.parameters.shift(i, by),
            Kind::Table => self.tables.shift(i, by),
        }
    }

    pub fn len(&self, kind: Kind) -> usize {
        match kind {
            Kind::Mesh => self.meshes.len(),
            Kind::Stop => self.stopping.len(),
            Kind::Report => self.reports.len(),
            Kind::Monitor => self.monitors.len(),
            Kind::Scene => self.scenes.len(),
            Kind::FieldFunction => self.field_functions.len(),
            Kind::DerivedPart => self.derived_parts.len(),
            Kind::Parameter => self.parameters.len(),
            Kind::Table => self.tables.len(),
        }
    }

    pub fn name_of(&self, kind: Kind, i: usize) -> Option<&str> {
        match kind {
            Kind::Mesh => self.meshes.get(i).map(|o| o.name.as_str()),
            Kind::Stop => self.stopping.get(i).map(|o| o.name.as_str()),
            Kind::Report => self.reports.get(i).map(|o| o.name.as_str()),
            Kind::Monitor => self.monitors.get(i).map(|o| o.name.as_str()),
            Kind::Scene => self.scenes.get(i).map(|o| o.name.as_str()),
            Kind::FieldFunction => self.field_functions.get(i).map(|o| o.name.as_str()),
            Kind::DerivedPart => self.derived_parts.get(i).map(|o| o.name.as_str()),
            Kind::Parameter => self.parameters.get(i).map(|o| o.name.as_str()),
            Kind::Table => self.tables.get(i).map(|o| o.name.as_str()),
        }
    }

    /// Read a case file (version 1 or 2). Relative paths in it are taken relative to the file.
    pub fn load(path: &Path) -> io::Result<Case> {
        let text = fs::read_to_string(path)?;
        let base = path.parent().unwrap_or(Path::new("."));
        let mut c = Case::read(&text, Some(base))?;
        c.read_tables(base);
        for p in &mut c.derived_parts.0 {
            if let fluidcraft_case::scene::PartShape::Stl { path, .. } = &mut p.shape {
                from_folder(base, path);
            }
        }
        for m in &mut c.meshes.0 {
            if let MeshKind::Polyhedral { source: PolySource::File { path, .. } } = &mut m.kind {
                from_folder(base, path);
            }
        }
        // 3D models shown in field scenes
        for sc in &mut c.scenes.0 {
            if let SceneKind::Field(f) = &mut sc.kind {
                for d in &mut f.displayers {
                    if let fluidcraft_case::scene::Shape::Model { path, .. } = &mut d.shape {
                        from_folder(base, path);
                    }
                }
            }
        }
        // an FSI modal model's mode file
        for f in &mut c.setup.fsi.0 {
            if let fluidcraft_case::fsi::Structure::Modal(fluidcraft_case::fsi::ModalSpec { file: Some(path), .. }) = &mut f.structure {
                from_folder(base, path);
            }
        }
        Ok(c)
    }

    pub fn from_toml(text: &str) -> io::Result<Case> {
        Case::read(text, None)
    }

    /// A case from a case file's text, the tunnel's paths taken from the folder `base` when
    /// given. They are taken before the case is made from them, so the template's inputs have
    /// them as the case has them: a path taken from the folder afterwards would count as a new
    /// part at the first sync, which makes the template's objects again (and a value you locked
    /// in one would go).
    pub fn read(text: &str, base: Option<&Path>) -> io::Result<Case> {
        let bad = |e: String| io::Error::new(io::ErrorKind::InvalidData, e);
        let mut f: CaseFile = toml::from_str(text).map_err(|e| bad(e.to_string()))?;
        if f.fluidcraft_case > CASE_VERSION {
            return Err(bad(format!(
                "case file version {} is newer than this FluidCraft. Update FluidCraft (Help > About shows your version): https://github.com/Assistance-Systems/Fluidcraft/releases/latest",
                f.fluidcraft_case
            )));
        }
        if let Some(base) = base {
            from_folder(base, &mut f.tunnel.stl);
            from_folder(base, &mut f.tunnel.out);
            crate::parts::resolve_paths(&mut f.tunnel.parts, base);
        }
        // a tunnel made of parts makes its setup from them at the first sync, from their files as
        // they are then; a setup stored before the setup followed the parts takes them then too
        let parts = std::mem::take(&mut f.tunnel.parts);
        let mut c = Case::from_tunnel(f.tunnel);
        c.tunnel.parts = parts;
        if let Some(v) = f.meshes {
            c.meshes = v;
        }
        if let Some(v) = f.solver {
            c.solver = v;
        }
        if let Some(v) = f.stopping {
            c.stopping = v;
        }
        let gave_reports = f.reports.is_some();
        if let Some(v) = f.reports {
            c.reports = v;
        }
        match f.monitors {
            Some(v) => c.monitors = v,
            // reports of its own and no plots: the standard plots draw the reports the file has
            None if gave_reports => c.fit_standard_plots_to_reports(),
            None => {}
        }
        if let Some(v) = f.scenes {
            c.scenes = v;
        }
        if let Some(v) = f.field_functions {
            c.field_functions = v;
        }
        if let Some(v) = f.views {
            c.views = v;
        }
        if let Some(v) = f.derived_parts {
            c.derived_parts = v;
        }
        if let Some(v) = f.study {
            c.study = v;
        }
        c.wind_comfort = f.wind_comfort;
        if let Some(v) = f.setup {
            c.setup = v;
            // an inlet's profile file is written beside the case file: made absolute here, as the
            // files of the parts are
            if let Some(base) = base {
                for p in &mut c.setup.parts.0 {
                    from_folder(base, &mut p.file);
                }
                for b in c.setup.every_boundary_mut() {
                    if let Some(p) = &mut b.profile {
                        p.resolve(base);
                    }
                }
            }
            // the fluid is the setup's material; a case saved before the lattice Boltzmann solver
            // took it from there ran with the tunnel's viscosity and density, which the material
            // takes then (the finite-volume solver took the material's)
            if matches!(c.solver.method, SolverMethod::Lbm { .. }) {
                c.material_follows_tunnel();
            }
            c.setup.fill_in_turbulence();
        }
        // a fluid inside the parts: the setup was made from their openings, so the ones it names
        // are no news, and a boundary deleted since stays away
        if c.fluid_inside() && c.is_tunnel_region() {
            c.template_inputs.domain = Some(fluidcraft_case::setup::Domain::inside());
            c.template_inputs.parts = c.tunnel.parts.clone();
        }
        // the inlet as it was saved: no change of yours
        c.inlet_synced = crate::model::Memo(c.main_inlet_speed());
        c.answer_synced = crate::model::Memo(c.headline_report().map(|r| r.name.clone()));
        c.reports_synced = crate::model::Memo(Some(c.reports_for()));
        c.directions_synced = crate::model::Memo(Some(c.standard_directions()));
        c.accepted = f.accepted;
        c.parameters = f.parameters;
        c.tables = f.tables;
        c.bindings = f.bindings;
        c.units = f.units;
        // numbers follow the parameters as they are in the file (edited by hand, perhaps); the
        // setup follows the tunnel at the first sync
        c.apply_bindings_with(false);
        Ok(c)
    }

    /// The standard plots ([`Case::from_tunnel`]'s) of a case file that gives its own reports and no plots draw the
    /// reports it has: a plot keeps those of its reports that exist and goes when none is left; the residual plot,
    /// which draws no reports, stays. Plots a file gives are kept as written.
    fn fit_standard_plots_to_reports(&mut self) {
        let reports = &self.reports;
        self.monitors.0 = std::mem::take(&mut self.monitors.0)
            .into_iter()
            .filter_map(|mut m| {
                if m.reports.is_empty() {
                    return Some(m);
                }
                m.reports.retain(|r| reports.find(r).is_some());
                (!m.reports.is_empty()).then_some(m)
            })
            .collect();
    }

    /// Read the tables the boundaries follow (Given as: Table, profiles from tables) from the
    /// case's tables into the boundaries, as a run starts. The first one that cannot be read is
    /// the error, with the boundary and the reason.
    pub fn bake_tables(&mut self) -> Result<(), String> {
        let tables = self.tables.clone();
        let find = |n: &str| tables.by_name(n).cloned();
        for r in self.setup.regions.0.iter_mut() {
            for b in r.boundaries.0.iter_mut().filter(|b| !b.table_names().is_empty()) {
                b.bake_tables(&find).map_err(|e| format!("boundary \"{}\" of region \"{}\": {e}", b.name, r.name))?;
            }
        }
        Ok(())
    }

    /// Problems of the boundaries that follow tables: a table or a column that is not there, a
    /// table without rows, and the runs that take only a table's first value.
    fn table_value_issues(&self) -> Vec<CaseIssue> {
        let mut v = vec![];
        let find = |n: &str| self.tables.by_name(n).cloned();
        for r in self.setup.regions.iter() {
            let phys = self.setup.physics.by_name(&r.physics);
            let in_time = phys.is_some_and(|p| p.time == fluidcraft_case::setup::Time::Transient);
            let single_phase_fv = matches!(self.solver.method, SolverMethod::FvRans { .. }) && phys.is_some_and(|p| !p.free_surface() && p.eulerian.is_none());
            for b in r.boundaries.iter().filter(|b| !b.table_names().is_empty()) {
                let node = NodePath::new(&["regions", &r.name, &b.name]);
                let mut baked = b.clone();
                if let Err(e) = baked.bake_tables(&find) {
                    let rule = if e.contains("not in the case") { "boundary.table_missing" } else { "boundary.table_columns" };
                    v.push(CaseIssue::error(node.clone(), format!("boundary \"{}\": {e}", b.name)).rule(rule).hint("Pick another table or column (boundary.table, boundary.profile, boundary.temperature_profile, boundary.turbulence_profile), or reload or extract the table (Tools > Tables)."));
                    continue;
                }
                if b.thin_wall.is_some() && (b.tables.temperature.is_some() || b.tables.temperature_profile.is_some()) {
                    v.push(
                        CaseIssue::warning(
                            node.clone(),
                            format!(
                                "boundary \"{}\": a temperature behind a thin wall does not follow its table: the run uses the temperature set ({})",
                                b.name,
                                In(
                                    match b.thermal {
                                        Some(fluidcraft_case::setup::ThermalBc::Temperature { value }) => value,
                                        _ => 0.0,
                                    },
                                    "K"
                                )
                            ),
                        )
                        .rule("boundary.table_thin_wall"),
                    );
                }
                for (what, t) in [("speed", baked.tables.speed.as_ref()), ("temperature", baked.tables.temperature.as_ref())] {
                    let Some(t) = t else { continue };
                    let first = t.at(0.0).unwrap_or_default();
                    if !single_phase_fv {
                        v.push(CaseIssue::warning(node.clone(), format!("boundary \"{}\": the {what} follows table \"{}\", which this solver does not follow in time: it runs with the value at time 0, {first}", b.name, t.name)).rule("boundary.table_ignored"));
                    } else if !in_time {
                        v.push(CaseIssue::warning(node.clone(), format!("boundary \"{}\": the {what} follows table \"{}\" but the run is steady: it uses the value at time 0, {first} {}", b.name, t.name, if what == "speed" { "m/s" } else { "K" })).rule("boundary.table_steady").hint("Switch the physics to transient for the value to follow the table."));
                    }
                }
                let over_the_surface = [
                    ("temperature", baked.tables.temperature_profile.as_ref().map(|t| &t.table.name)),
                    ("turbulence", baked.tables.turbulence_profile.as_ref().map(|t| &t.table.name)),
                ];
                for (what, table) in over_the_surface {
                    let Some(table) = table.filter(|_| !single_phase_fv) else { continue };
                    v.push(CaseIssue::warning(node.clone(), format!("boundary \"{}\": the {what} over its surface follows table \"{table}\", which this solver does not read: the run takes the one {what} the boundary has", b.name)).rule("boundary.table_ignored"));
                }
            }
        }
        v
    }

    /// Read the functions the boundaries' values follow (Given as: Function) with the case's
    /// parameters, as a run starts. The first one that gives no value is the error.
    pub fn read_functions(&mut self) -> Result<(), String> {
        let values = self.parameter_values();
        for r in self.setup.regions.0.iter_mut() {
            for b in r.boundaries.0.iter_mut().filter(|b| !b.functions.is_empty()) {
                b.read_functions(&values).map_err(|e| format!("boundary \"{}\" of region \"{}\": {e}", b.name, r.name))?;
            }
        }
        Ok(())
    }

    /// Why a run of this case does not follow a function at the number `field` of a boundary of
    /// `region`, and what to do about it; `None` when it does (see [`fluidcraft_case::function`]).
    pub fn no_function(&self, region: &fluidcraft_case::setup::Region, b: &fluidcraft_case::setup::Boundary, field: &str) -> Option<(String, &'static str)> {
        let phys = self.setup.physics.by_name(&region.physics);
        // who follows them: the pressure-based finite-volume solver of one fluid
        let solver = match (&self.solver.method, phys) {
            (SolverMethod::FvRans { .. }, Some(p)) if p.free_surface() => Some("the free-surface solver"),
            (SolverMethod::FvRans { .. }, Some(p)) if p.eulerian.is_some() => Some("the Eulerian multiphase solver"),
            (SolverMethod::FvRans { .. }, _) => None,
            (SolverMethod::FvDensity { .. }, _) => Some("the density-based solver"),
            _ => Some("the lattice Boltzmann solver"),
        };
        let thermal = field == "thermal.value";
        let wall = matches!(b.kind, fluidcraft_case::setup::BoundaryKind::Wall { .. });
        if let Some(s) = solver {
            Some((format!("{s} takes one value of {field} for all of the surface"), "The finite-volume solver of a single fluid follows functions (solver.set, method fv_rans)."))
        } else if thermal && b.thermal.is_some_and(|t| t.outside_resistance(b.thin_wall).is_some()) {
            Some(("a temperature behind a thin wall follows no function".into(), "Take the thin wall off (boundary.thin_wall), or use one temperature."))
        } else if thermal && wall && phys.is_some_and(|p| p.film.is_some()) {
            Some(("the heat of a wall with a liquid film follows no function".into(), "Use one temperature or heat flux for the wall."))
        } else if field == "pressure" && b.target_mass_flow.is_some() {
            Some(("the outlet's target mass flow sets its pressure".into(), "Take the target mass flow off (boundary.target_mass_flow), or use one pressure."))
        } else {
            None
        }
    }

    /// Problems of the boundaries whose values follow functions: one that does not hold, a run that
    /// does not follow it, and a steady run of one that changes with time.
    fn function_issues(&self) -> Vec<CaseIssue> {
        use fluidcraft_case::setup::Time;
        let mut v = vec![];
        if self.setup.regions.iter().all(|r| r.boundaries.iter().all(|b| b.functions.is_empty())) {
            return v;
        }
        let values = self.parameter_values();
        for r in self.setup.regions.iter() {
            let steady = self.setup.physics.by_name(&r.physics).is_some_and(|p| p.time != Time::Transient);
            for b in r.boundaries.iter() {
                let node = NodePath::new(&["regions", &r.name, &b.name]);
                for f in &b.functions {
                    let wrong = |why: String, rule: &'static str, hint: &str| {
                        let off = json!({"region": r.name, "name": b.name, "field": f.field, "expression": null});
                        CaseIssue::error(node.clone(), format!("boundary \"{}\": {why}", b.name)).rule(rule).hint(hint).fix("Use the number", "boundary.function", off)
                    };
                    let made = match b.check_function(&f.field, &f.expression, &values) {
                        Ok(made) => made,
                        Err(e) => {
                            v.push(wrong(e, "boundary.function", "Change the function (boundary.function), or let the number stand alone."));
                            continue;
                        }
                    };
                    if let Some((why, hint)) = self.no_function(r, b, &f.field) {
                        v.push(wrong(format!("{} follows a function, but {why}", f.field), "boundary.function_ignored", hint));
                    } else if made.in_time() && steady {
                        v.push(
                            CaseIssue::warning(node.clone(), format!("boundary \"{}\": the function of {} changes with time but the run is steady: it uses its value at time 0", b.name, f.field))
                                .rule("boundary.function_steady")
                                .hint("Switch the physics to transient (physics.set_time) for the value to follow the time."),
                        );
                    }
                }
            }
        }
        v
    }

    /// Read the rows of the file tables from their copies in `base`, the case file's folder. A table whose
    /// file cannot be read keeps no rows; the problem is in the returned notes (and case.check).
    fn read_tables(&mut self, base: &Path) -> Vec<String> {
        self.tables.0.iter_mut().filter(|t| t.extract.is_none()).filter_map(|t| t.read_copy(base).err()).collect()
    }

    /// Have this case, made when its folder was `from`, use the files of the folder `to`, where `now`, the case as it
    /// is there, has them: the folder has been moved, or this is of a copy. A file that `now` still has in `from` is
    /// that one.
    pub fn move_with(&mut self, now: &Case, from: &Path, to: &Path) {
        let mut now = now.clone();
        let there: std::collections::HashSet<&PathBuf> =
            paths_of(&mut now.tunnel, Some(&mut now.meshes), Some(&mut now.scenes), Some(&mut now.derived_parts), Some(&mut now.setup)).into_iter().map(|p| &*p).collect();
        let own = paths_of(&mut self.tunnel, Some(&mut self.meshes), Some(&mut self.scenes), Some(&mut self.derived_parts), Some(&mut self.setup));
        // (the inputs the template's objects were made from too, or they would be made again)
        for p in own.into_iter().chain(paths_of(&mut self.template_inputs, None, None, None, None)) {
            let Ok(inside) = p.strip_prefix(from) else { continue };
            let moved = to.join(inside);
            if there.contains(&moved) || !there.contains(p) && !p.exists() && moved.exists() {
                *p = moved;
            }
        }
    }

    /// The case as the text of a case file, its paths as they are in the case.
    pub fn to_toml(&self) -> io::Result<String> {
        self.to_toml_in(&[])
    }

    /// The text of a case file that is written to the folder `folders` name ([`into_folder`]): the paths
    /// [`Case::load`] takes from the file's folder are written relative to it when they lie inside it
    /// ([`CaseFile::relative_to`]), so the folder can move. With no folder every path is written as it is. The
    /// case itself keeps its paths either way.
    fn to_toml_in(&self, folders: &[&Path]) -> io::Result<String> {
        // the setup as it follows the tunnel now, and the tunnel as it follows the setup (the
        // speed of an inlet you changed)
        let mut me = self.clone();
        me.sync_setup();
        let mut f = CaseFile {
            fluidcraft_case: CASE_VERSION,
            tunnel: me.tunnel_opts(),
            meshes: Some(self.meshes.clone()),
            solver: Some(self.solver.clone()),
            stopping: Some(self.stopping.clone()),
            reports: Some(self.reports.clone()),
            monitors: Some(self.monitors.clone()),
            scenes: Some(self.scenes.clone()),
            field_functions: (!self.field_functions.is_empty()).then(|| self.field_functions.clone()),
            derived_parts: (!self.derived_parts.is_empty()).then(|| self.derived_parts.clone()),
            views: (!self.views.is_empty()).then(|| self.views.clone()),
            study: (!self.study.is_empty()).then(|| self.study.clone()),
            wind_comfort: self.wind_comfort.clone(),
            tables: self.tables.clone(),
            setup: Some(me.setup),
            accepted: self.accepted.clone(),
            parameters: self.parameters.clone(),
            bindings: self.bindings.clone(),
            units: self.units.clone(),
        };
        f.relative_to(folders);
        toml::to_string(&f).map_err(io::Error::other)
    }

    /// Write the case to `path`. The file there is replaced only once the whole new one is on the
    /// disk, so a save that fails (a full disk, a network folder that went away) leaves it as it was.
    pub fn save(&self, path: &Path) -> io::Result<()> {
        let given = path.parent().unwrap_or(Path::new(""));
        let base = if given.as_os_str().is_empty() { Path::new(".") } else { given };
        // the paths under the case file's folder are written relative to it, as `load` takes them from it,
        // so the folder can be moved or copied
        let absolute = std::path::absolute(base).unwrap_or_else(|_| base.to_path_buf());
        fluidcraft_case::restart::write_atomic(path, self.to_toml_in(&[absolute.as_path(), given])?.as_bytes())?;
        // the file tables' copies go beside the case file, so the case stays portable
        for t in self.tables.iter().filter(|t| t.extract.is_none() && !t.rows.is_empty()) {
            t.write_copy(base)?;
        }
        Ok(())
    }
}

/// Take the path `p` from the folder `base` when it is relative. A case file has `/` between the names of a path;
/// here they get what this system has, so that the path reads as the one a run was made with: two cases are
/// compared by their text, and on Windows `meshes/a.msh` would look like another file than `meshes\a.msh`.
pub(crate) fn from_folder(base: &Path, p: &mut PathBuf) {
    if p.is_relative() && !p.as_os_str().is_empty() {
        *p = base.join(p.components().collect::<PathBuf>());
    }
}

/// The reverse of [`from_folder`]: write the path `p` relative to the folder it lies inside, written with `/`
/// (every system reads it, so a case saved on Windows opens on Linux and macOS; the folder itself is `.`).
/// `folders` has the case file's folder as an absolute path and as the case file's path gave it (empty for a bare
/// file name): an absolute path is taken from the first, a relative one from the second, as a case opened through a
/// relative path has relative paths that start with its folder. A path outside the folder, one that climbs out of
/// it with `..` and a relative path that does not start with the folder stay as they are.
fn into_folder(folders: &[&Path], p: &mut PathBuf) {
    let Some(base) = folders.iter().find(|f| !f.as_os_str().is_empty() && f.is_absolute() == p.is_absolute()) else { return };
    let Ok(inside) = p.strip_prefix(base) else { return };
    let names: Option<Vec<&str>> = inside.components().map(|c| if let std::path::Component::Normal(n) = c { n.to_str() } else { None }).collect();
    if let Some(joined) = names.map(|n| n.join("/")) {
        *p = PathBuf::from(if joined.is_empty() { ".".to_string() } else { joined });
    }
}

// ----------------------------------------------------------------------------------------
// Edits

/// A mesh as `mesh.add` takes it. There `"prism_layers": 0` asks for none, so the automatic
/// choice (0 in the mesh itself) is left out.
fn as_new_mesh<S: serde::Serializer>(mesh: &MeshSpec, s: S) -> Result<S::Ok, S::Error> {
    let mut v = serde_json::to_value(mesh).map_err(serde::ser::Error::custom)?;
    leave_out_automatic_layers(&mut v);
    v.serialize(s)
}

/// Takes the automatic layer count out of a mesh object, for `mesh.add` (see [`as_new_mesh`]).
pub fn leave_out_automatic_layers(mesh: &mut serde_json::Value) {
    if mesh.get("prism_layers").and_then(serde_json::Value::as_u64) == Some(0) {
        if let Some(m) = mesh.as_object_mut() {
            m.remove("prism_layers");
        }
    }
}

/// A change to a case, as a value: the simulation tree's menus produce these, and other front
/// ends (scripts, an MCP server) can send the same ones. Serialised with a stable id in
/// `command` and the parameters beside it, e.g.
/// `{"command": "object.rename", "kind": "report", "name": "Drag force", "new_name": "Fx"}`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "command")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Edit {
    #[serde(rename = "mesh.add")]
    AddMesh {
        #[serde(serialize_with = "as_new_mesh")]
        #[cfg_attr(feature = "schema", schemars(with = "MeshSpec"))]
        mesh: MeshSpec,
    },
    #[serde(rename = "stopping.add")]
    AddStop { criterion: StopCriterion },
    #[serde(rename = "report.add")]
    AddReport { report: Report },
    #[serde(rename = "monitor.add")]
    AddMonitor { monitor: Monitor },
    #[serde(rename = "scene.add")]
    AddScene { scene: Scene },
    /// Add a field made from others by an expression, e.g. `mag($Velocity) / 20`.
    #[serde(rename = "field_function.add")]
    AddFieldFunction { function: fluidcraft_case::scene::FieldFunction },
    /// Add a shape for scenes to draw on, seed from and probe: a plane, isosurface, threshold,
    /// sphere, box, cylinder, line, point or a surface from an STL file.
    #[serde(rename = "derived_part.add")]
    AddDerivedPart { part: fluidcraft_case::scene::DerivedPart },
    /// Add a table: the values of fields on boundaries and derived parts, a row per face
    /// centre, cell centre or vertex with its X, Y and Z (table.extract reads them,
    /// table.export writes them as CSV).
    #[serde(rename = "table.add")]
    AddTable { table: fluidcraft_case::table::Table },
    /// Save a camera under a name, for any field scene to look from: the view of scene
    /// `from_scene`, or `camera` (a custom view as a scene's `view` gives it). Saving under a name
    /// that exists replaces that view.
    #[serde(rename = "view.add")]
    AddView {
        name: String,
        #[serde(default)]
        from_scene: Option<String>,
        #[serde(default)]
        camera: Option<fluidcraft_case::scene::View>,
    },
    /// Rename a named view.
    #[serde(rename = "view.rename")]
    RenameView { name: String, new_name: String },
    /// Delete a named view.
    #[serde(rename = "view.delete")]
    DeleteView { name: String },
    #[serde(rename = "object.rename")]
    Rename { kind: Kind, name: String, new_name: String },
    #[serde(rename = "object.duplicate")]
    Duplicate { kind: Kind, name: String },
    #[serde(rename = "object.delete")]
    Delete { kind: Kind, name: String },
    /// Move an object up (`by` = -1) or down (+1) in its list, or further (`by` = 3: three
    /// places later), the others closing up.
    #[serde(rename = "object.move")]
    Move { kind: Kind, name: String, by: isize },
    /// Switch the solver method. If the current mesh does not suit it, the first mesh that
    /// does is used, or a suitable one is added.
    #[serde(rename = "solver.set")]
    SetSolver { method: SolverMethod },
    #[serde(rename = "solver.use_mesh")]
    UseMesh { mesh: String },
    #[serde(rename = "stopping.enable")]
    EnableStop { name: String, enabled: bool },
    /// Switch every stopping criterion on or off at once (the folder's Enable all / Disable all).
    #[serde(rename = "stopping.enable_all")]
    EnableAllStops { enabled: bool },
    #[serde(rename = "monitor.set_reports")]
    SetMonitorReports { name: String, reports: Vec<String> },
    /// How a residual plot scales the residuals ([`Normalisation`]); a steady run's Residual
    /// limit reads them as the case's (first) residual plot shows them, also while it runs.
    #[serde(rename = "monitor.normalisation")]
    SetMonitorNormalisation { name: String, normalisation: Normalisation },
    /// Accept a deviation from best practice on purpose: the advisor's advice `rule` at tree
    /// node `node` then shows as accepted, with your reason, instead of as a warning. The
    /// reason is kept in the case file and listed in reports.
    #[serde(rename = "advice.accept")]
    AcceptAdvice { rule: String, node: String, reason: String },
    /// Take back an accepted deviation: the advice shows as a warning again.
    #[serde(rename = "advice.revoke")]
    RevokeAdvice { rule: String, node: String },
}

/// The object an edit made or changed, so a front end can select it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct Touched {
    pub kind: Option<Kind>,
    pub index: usize,
    pub name: String,
}

impl Edit {
    /// The stable id of this edit, as serialised in `command`.
    pub fn id(&self) -> &'static str {
        match self {
            Edit::AddMesh { .. } => "mesh.add",
            Edit::AddStop { .. } => "stopping.add",
            Edit::AddReport { .. } => "report.add",
            Edit::AddMonitor { .. } => "monitor.add",
            Edit::AddScene { .. } => "scene.add",
            Edit::AddFieldFunction { .. } => "field_function.add",
            Edit::AddDerivedPart { .. } => "derived_part.add",
            Edit::AddTable { .. } => "table.add",
            Edit::AddView { .. } => "view.add",
            Edit::RenameView { .. } => "view.rename",
            Edit::DeleteView { .. } => "view.delete",
            Edit::Rename { .. } => "object.rename",
            Edit::Duplicate { .. } => "object.duplicate",
            Edit::Delete { .. } => "object.delete",
            Edit::Move { .. } => "object.move",
            Edit::SetSolver { .. } => "solver.set",
            Edit::UseMesh { .. } => "solver.use_mesh",
            Edit::EnableStop { .. } => "stopping.enable",
            Edit::EnableAllStops { .. } => "stopping.enable_all",
            Edit::SetMonitorReports { .. } => "monitor.set_reports",
            Edit::SetMonitorNormalisation { .. } => "monitor.normalisation",
            Edit::AcceptAdvice { .. } => "advice.accept",
            Edit::RevokeAdvice { .. } => "advice.revoke",
        }
    }
}

impl Case {
    /// Where the object is in its list, or that there is none.
    pub fn index_of(&self, kind: Kind, name: &str) -> Result<usize, String> {
        let i = match kind {
            Kind::Mesh => self.meshes.find(name),
            Kind::Stop => self.stopping.find(name),
            Kind::Report => self.reports.find(name),
            Kind::Monitor => self.monitors.find(name),
            Kind::Scene => self.scenes.find(name),
            Kind::FieldFunction => self.field_functions.find(name),
            Kind::DerivedPart => self.derived_parts.find(name),
            Kind::Parameter => self.parameters.find(name),
            Kind::Table => self.tables.find(name),
        };
        i.ok_or_else(|| format!("no {} named \"{name}\"", kind_word(kind)))
    }

    fn touched(&self, kind: Kind, index: usize) -> Touched {
        Touched { kind: Some(kind), index, name: self.name_of(kind, index).unwrap_or_default().to_string() }
    }

    /// Apply an edit. Returns the object it made or changed.
    pub fn apply(&mut self, e: Edit) -> Result<Touched, String> {
        self.sync_setup();
        Ok(match e {
            Edit::AddMesh { mesh } => {
                let i = self.meshes.add(mesh);
                self.touched(Kind::Mesh, i)
            }
            Edit::AddStop { mut criterion } => {
                if criterion.name.trim().is_empty() {
                    criterion.name = criterion.kind.default_name();
                }
                let i = self.stopping.add(criterion);
                self.touched(Kind::Stop, i)
            }
            Edit::AddReport { mut report } => {
                report.name = self.reports.unique_name(&report.name);
                self.complete_report(&mut report)?;
                // a display unit of another kind than the report's ("m/s" for a force) is refused
                if let Some(e) = display_problem(&self.reports, &report) {
                    return Err(e);
                }
                let i = self.reports.add(report);
                self.touched(Kind::Report, i)
            }
            Edit::AddMonitor { monitor } => {
                let i = self.monitors.add(monitor);
                self.touched(Kind::Monitor, i)
            }
            Edit::AddScene { scene } => {
                let i = self.scenes.add(scene);
                self.touched(Kind::Scene, i)
            }
            Edit::AddFieldFunction { function } => {
                let i = self.field_functions.add(function);
                self.touched(Kind::FieldFunction, i)
            }
            Edit::AddDerivedPart { part } => {
                let i = self.derived_parts.add(part);
                self.touched(Kind::DerivedPart, i)
            }
            Edit::AddTable { table } => {
                let i = self.tables.add(table);
                self.touched(Kind::Table, i)
            }
            Edit::AddView { name, from_scene, camera } => {
                let name = name.trim().to_string();
                if name.is_empty() {
                    return Err("give the view a name".into());
                }
                let camera = match (camera, from_scene) {
                    (Some(c), _) => c,
                    (None, Some(s)) => match self.scenes.by_name(&s).map(|x| &x.kind) {
                        Some(SceneKind::Field(f)) => f.view,
                        Some(_) => return Err(format!("scene \"{s}\" is not a field scene: it has no view to save")),
                        None => return Err(format!("there is no scene \"{s}\"")),
                    },
                    (None, None) => return Err("give from_scene (a field scene to take the view of) or camera".into()),
                };
                let nv = fluidcraft_case::scene::NamedView { name: name.clone(), camera };
                let i = match self.views.find(&name) {
                    Some(i) => {
                        *self.views.get_mut(i).expect("found") = nv;
                        i
                    }
                    None => self.views.add(nv),
                };
                Touched { kind: None, index: i, name }
            }
            Edit::RenameView { name, new_name } => {
                let i = self.views.find(&name).ok_or_else(|| format!("there is no named view \"{name}\""))?;
                let new_name = new_name.trim().to_string();
                if new_name.is_empty() {
                    return Err("give the view a name".into());
                }
                if self.views.find(&new_name).is_some_and(|j| j != i) {
                    return Err(format!("there is already a view called \"{new_name}\""));
                }
                self.views.get_mut(i).expect("found").name = new_name.clone();
                Touched { kind: None, index: i, name: new_name }
            }
            Edit::DeleteView { name } => {
                let i = self.views.find(&name).ok_or_else(|| format!("there is no named view \"{name}\""))?;
                self.views.remove(i);
                Touched { kind: None, index: i, name }
            }
            Edit::Rename { kind, name, new_name } => {
                let i = self.index_of(kind, &name)?;
                self.rename(kind, i, &new_name)?;
                self.touched(kind, i)
            }
            Edit::Duplicate { kind, name } => {
                let i = self.index_of(kind, &name)?;
                let j = self.duplicate(kind, i).ok_or("could not duplicate")?;
                self.touched(kind, j)
            }
            Edit::Delete { kind, name } => {
                let i = self.index_of(kind, &name)?;
                if kind == Kind::Mesh && self.meshes.len() == 1 {
                    return Err("the case needs at least one mesh".into());
                }
                // a field function something reads stays until nothing does
                let users = if kind == Kind::FieldFunction { self.field_users(&name) } else { vec![] };
                if !users.is_empty() {
                    let list: Vec<String> = users.iter().map(|(k, n)| format!("{} \"{n}\"", kind_word(*k))).collect();
                    return Err(format!("field function \"{name}\" is used by {}: change or delete {} first", list.join(", "), if users.len() == 1 { "it" } else { "them" }));
                }
                if kind == Kind::Parameter {
                    let users = self.parameter_users(&name);
                    if !users.is_empty() {
                        let them = if users.len() == 1 { "it" } else { "them" };
                        return Err(format!("parameter \"{name}\" is used by {}: unbind {them} (value.unbind) or change {them} first", users.join(", ")));
                    }
                }
                let was = self.before_the_mesh_changes();
                if kind == Kind::Mesh {
                    self.boundaries_leave_with(i);
                }
                self.remove(kind, i);
                if kind == Kind::Mesh && self.solver.mesh == name {
                    let m = self.meshes.iter().find(|m| m.kind.fits(&self.solver.method)).or(self.meshes.get(0)).map(|m| m.name.clone());
                    self.solver.mesh = m.unwrap_or_default();
                    self.follow_the_mesh(was);
                }
                Touched { kind: Some(kind), index: i, name }
            }
            Edit::Move { kind, name, by } => {
                let i = self.index_of(kind, &name)?;
                let j = self.shift(kind, i, by).ok_or("cannot move further")?;
                self.touched(kind, j)
            }
            Edit::SetSolver { method } => {
                let was_fv = matches!(self.solver.method, SolverMethod::FvRans { .. });
                let kind_before = self.solver.method.run_kind();
                let (family, level, steady) = (self.solver.method.is_fv(), crate::preflight::level_of(self), crate::preflight::steady_level(self));
                let fits = self.active_mesh().is_some_and(|m| m.kind.fits(&method));
                let was = self.before_the_mesh_changes();
                if !fits {
                    let i = match self.meshes.iter().position(|m| m.kind.fits(&method)) {
                        Some(i) => i,
                        None => {
                            let kind = match method {
                                SolverMethod::Lbm { .. } => MeshKind::Lattice { cells: self.tunnel.cells },
                                SolverMethod::FvRans { .. } | SolverMethod::FvDensity { .. } => {
                                    MeshKind::Polyhedral { source: PolySource::automated() }
                                }
                            };
                            self.meshes.add(MeshSpec::new(kind.default_name(), kind))
                        }
                    };
                    let now = self.meshes.get(i).unwrap().name.clone();
                    let before = std::mem::replace(&mut self.solver.mesh, now.clone());
                    // a scene of the mesh the runs used shows the one they use from now on
                    for s in self.scenes.0.iter_mut() {
                        if let SceneKind::Mesh { mesh, also } = &mut s.kind {
                            if *mesh == before && also.is_empty() {
                                *mesh = now.clone();
                            }
                        }
                    }
                }
                self.solver.method = method;
                if !fits {
                    self.follow_the_mesh(was);
                }
                // the physics is what the run uses: give it the solver's model and time scheme.
                // Coming over from the lattice Boltzmann solver with the default model (what the
                // solver menu sends) keeps a model you picked earlier, or leaves the choice to
                // FluidCraft; any other model is your pick.
                if let SolverMethod::FvRans { time, turbulence } = self.solver.method {
                    use fluidcraft_case::setup::Turbulence as T;
                    let t = if time == TimeScheme::Steady { fluidcraft_case::setup::Time::Steady } else { fluidcraft_case::setup::Time::Transient };
                    let model = turbulence.turbulence();
                    let provisional = !was_fv && model == T::KOmegaSst;
                    for c in self.setup.physics.0.iter_mut() {
                        if c.turbulence != model || c.time != t {
                            if provisional {
                                match c.turbulence_choice.as_ref().filter(|r| r.locked && (r.value.is_rans() || r.value == T::Laminar)) {
                                    Some(r) => c.turbulence = r.value,
                                    None => c.auto_turbulence(model),
                                }
                            } else if c.turbulence != model {
                                c.pick_turbulence(model);
                            }
                            c.time = t;
                            c.provenance.touch();
                        }
                        // the pressure-based solver starts from a constant density (incompressible flow, the
                        // lattice's and most runs' choice); its ideal gas, up to about Mach 0.8, is the user's
                        // choice afterwards (Density: ideal gas), and the advisor offers it where it matters
                        if !c.equation_of_state.is_constant_density() {
                            c.equation_of_state = fluidcraft_case::setup::EquationOfState::ConstantDensity;
                            c.provenance.touch();
                        }
                    }
                    self.setup.resolve();
                    self.setup.refresh_auto();
                }
                // the density-based solver runs flow of an ideal gas, inviscid, laminar or k-ω SST, steady
                // or in time: the physics becomes that (air's molar mass, heat on, pressures relative to sea
                // level), and a turbulence model gives way to inviscid flow (k-ω SST is chosen afterwards,
                // for a mesh that resolves the wall layer)
                if let SolverMethod::FvDensity { .. } = self.solver.method {
                    use fluidcraft_case::setup::{EquationOfState, Time, Turbulence};
                    for c in self.setup.physics.0.iter_mut().filter(|c| !c.free_surface()) {
                        let mut changed = false;
                        if c.equation_of_state.is_constant_density() {
                            c.equation_of_state = EquationOfState::air();
                            changed = true;
                        }
                        if !matches!(c.turbulence, Turbulence::Inviscid | Turbulence::Laminar) {
                            c.pick_turbulence(Turbulence::Inviscid);
                            changed = true;
                        }
                        let t = if matches!(self.solver.method, SolverMethod::FvDensity { time: TimeScheme::Transient, .. }) { Time::Transient } else { Time::Steady };
                        if c.time != t {
                            c.time = t;
                            changed = true;
                        }
                        if changed {
                            c.provenance.touch();
                        }
                    }
                    self.setup.resolve();
                    self.setup.refresh_auto();
                }
                // the fidelity you picked comes along to the other solver's mesh
                if let Some(l) = level.filter(|_| self.solver.method.is_fv() != family) {
                    crate::preflight::carry_level(self, l);
                }
                self.sync_solver_from_physics();
                // a steady run stops at its residuals and maximum steps, a transient one in time
                self.adapt_criteria(kind_before, steady);
                Touched { kind: None, index: 0, name: self.solver_in_words() }
            }
            Edit::UseMesh { mesh } => {
                let i = self.index_of(Kind::Mesh, &mesh)?;
                let was = self.before_the_mesh_changes();
                self.solver.mesh = mesh;
                self.follow_the_mesh(was);
                self.touched(Kind::Mesh, i)
            }
            Edit::EnableStop { name, enabled } => {
                let i = self.index_of(Kind::Stop, &name)?;
                self.stopping.get_mut(i).unwrap().enabled = enabled;
                self.touched(Kind::Stop, i)
            }
            Edit::EnableAllStops { enabled } => {
                if self.stopping.is_empty() {
                    return Err("the case has no stopping criteria".into());
                }
                for c in &mut self.stopping.0 {
                    c.enabled = enabled;
                }
                self.touched(Kind::Stop, 0)
            }
            Edit::SetMonitorReports { name, reports } => {
                let i = self.index_of(Kind::Monitor, &name)?;
                if let Some(r) = reports.iter().find(|r| self.reports.find(r).is_none()) {
                    return Err(format!("no report named \"{r}\""));
                }
                self.monitors.get_mut(i).unwrap().reports = reports;
                self.touched(Kind::Monitor, i)
            }
            Edit::SetMonitorNormalisation { name, normalisation } => {
                let i = self.index_of(Kind::Monitor, &name)?;
                let m = self.monitors.get_mut(i).unwrap();
                if !m.residuals {
                    return Err(format!("plot \"{name}\" shows reports: only a residual plot normalises its residuals"));
                }
                m.normalisation = normalisation;
                self.touched(Kind::Monitor, i)
            }
            Edit::AcceptAdvice { rule, node, reason } => {
                if fluidcraft_advisor::rule(&rule).is_none() {
                    return Err(format!("\"{rule}\" is not best-practice advice (advice.rules lists them); errors must be fixed"));
                }
                let reason = reason.trim().to_string();
                if reason.is_empty() {
                    return Err("give the reason the deviation is fine for this case: it is kept with the case and shown in reports".into());
                }
                let node = NodePath(node);
                match self.accepted.iter_mut().find(|a| a.rule == rule && a.node == node) {
                    Some(a) => a.reason = reason,
                    None => self.accepted.push(fluidcraft_advisor::Accepted { rule, node: node.clone(), reason }),
                }
                Touched { kind: None, index: 0, name: node.0 }
            }
            Edit::RevokeAdvice { rule, node } => {
                let node = NodePath(node);
                let n = self.accepted.len();
                self.accepted.retain(|a| !(a.rule == rule && a.node == node));
                if self.accepted.len() == n {
                    return Err(format!("no accepted deviation {rule} at {node}"));
                }
                Touched { kind: None, index: 0, name: node.0 }
            }
        })
    }
}

#[derive(Serialize, Deserialize)]
struct CaseFile {
    #[serde(alias = "flowcraft_case")] // rename-keep: case files written before the rename
    fluidcraft_case: u32,
    tunnel: TunnelOpts,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    solver: Option<SolverSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    meshes: Option<ObjectList<MeshSpec>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    stopping: Option<ObjectList<StopCriterion>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    reports: Option<ObjectList<Report>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    monitors: Option<ObjectList<Monitor>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    scenes: Option<ObjectList<Scene>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    field_functions: Option<ObjectList<fluidcraft_case::scene::FieldFunction>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    derived_parts: Option<ObjectList<fluidcraft_case::scene::DerivedPart>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    views: Option<ObjectList<fluidcraft_case::scene::NamedView>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    study: Option<crate::study::Study>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    wind_comfort: Option<fluidcraft_case::wind_comfort::WindComfort>,
    /// Tables (`[[tables]]`): a file table's rows are in its file under `tables/` next to the case
    /// file; an extracted table keeps how it is made, and its rows are read from a run's fields.
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    tables: ObjectList<fluidcraft_case::table::Table>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    setup: Option<fluidcraft_case::setup::Setup>,
    /// Deviations from best practice accepted with a reason (`[[accepted]]`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    accepted: Vec<fluidcraft_advisor::Accepted>,
    /// Global parameters (`[[parameters]]`).
    #[serde(default, skip_serializing_if = "ObjectList::is_empty")]
    parameters: ObjectList<fluidcraft_case::params::Parameter>,
    /// Numbers that follow the parameters (`[[bindings]]`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    bindings: Vec<fluidcraft_case::params::Binding>,
    /// The case's own preferred units (`[units]`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    units: Option<fluidcraft_case::units::Preferred>,
}

impl CaseFile {
    /// The paths [`Case::load`] takes from the case file's folder (`folders`, [`into_folder`]), written relative to
    /// it when they lie inside it, the reverse of what `load` does, path for path ([`paths_of`]). The file tables'
    /// copies are relative to the folder already. A path outside the folder stays as it is. Keep this in step with
    /// `load`.
    fn relative_to(&mut self, folders: &[&Path]) {
        for p in paths_of(&mut self.tunnel, self.meshes.as_mut(), self.scenes.as_mut(), self.derived_parts.as_mut(), self.setup.as_mut()) {
            into_folder(folders, p);
        }
    }
}

/// The paths of a case that go with its folder: the tunnel's STL, output folder and parts, the mesh files, the
/// STL files of derived parts, the 3D models of field scenes, the files of the set-up's parts, the mode files of
/// FSI structures and the inlet profiles' files.
fn paths_of<'a>(
    tunnel: &'a mut TunnelOpts,
    meshes: Option<&'a mut ObjectList<MeshSpec>>,
    scenes: Option<&'a mut ObjectList<Scene>>,
    derived_parts: Option<&'a mut ObjectList<fluidcraft_case::scene::DerivedPart>>,
    setup: Option<&'a mut fluidcraft_case::setup::Setup>,
) -> Vec<&'a mut PathBuf> {
    use crate::parts::PartSource;
    let mut all = vec![&mut tunnel.stl, &mut tunnel.out];
    all.extend(tunnel.parts.iter_mut().filter_map(|p| match &mut p.source {
        PartSource::Parametric { design: path, .. } | PartSource::Discrete { file: path, .. } | PartSource::Buildings { file: path, .. } => Some(path),
        _ => None,
    }));
    all.extend(derived_parts.into_iter().flat_map(|l| l.0.iter_mut()).filter_map(|p| match &mut p.shape {
        fluidcraft_case::scene::PartShape::Stl { path, .. } => Some(path),
        _ => None,
    }));
    all.extend(meshes.into_iter().flat_map(|l| l.0.iter_mut()).filter_map(|m| match &mut m.kind {
        MeshKind::Polyhedral { source: PolySource::File { path, .. } } => Some(path),
        _ => None,
    }));
    for sc in scenes.into_iter().flat_map(|l| l.0.iter_mut()) {
        let SceneKind::Field(f) = &mut sc.kind else { continue };
        all.extend(f.displayers.iter_mut().filter_map(|d| match &mut d.shape {
            fluidcraft_case::scene::Shape::Model { path, .. } => Some(path),
            _ => None,
        }));
    }
    if let Some(setup) = setup {
        all.extend(setup.parts.0.iter_mut().map(|p| &mut p.file));
        all.extend(setup.fsi.0.iter_mut().filter_map(|f| match &mut f.structure {
            fluidcraft_case::fsi::Structure::Modal(m) => m.file.as_mut(),
            _ => None,
        }));
        all.extend(setup.regions.0.iter_mut().flat_map(|r| r.boundaries.0.iter_mut()).chain(setup.other_inlets.iter_mut()).filter_map(|b| b.profile.as_mut()).map(|p| &mut p.file));
    }
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_report_shows_its_values_in_its_display_unit() {
        let none = ObjectList::default();
        let shown = |r: &Report, si: f64| {
            let s = shown_as(&none, r);
            assert!((s.si(s.of(si)) - si).abs() < 1e-9 * si, "{s:?}");
            (s.unit.clone(), s.of(si))
        };
        let mut r = Report::force("Drag force", [1.0, 0.0, 0.0]);
        assert_eq!(shown(&r, 1500.0), ("N".to_string(), 1500.0));
        r.display_unit = Some("kN".into());
        assert_eq!(shown(&r, 1500.0), ("kN".to_string(), 1.5));
        // moments, pressures, speeds and areas
        let probe = |q| Report::new("p", ReportKind::Probe { at: [0.0; 3], quantity: q, field: None, at_part: None, field_unit: String::new() });
        for (r, unit, si, there) in [
            (Report::new("M", ReportKind::Moment { axis: [0.0, 0.0, 1.0], about: [0.0; 3] }), "kN m", 2000.0, 2.0),
            (probe(ProbeQuantity::Pressure), "bar", 1e5, 1.0),
            (probe(ProbeQuantity::Speed), "km/h", 10.0, 36.0),
            (Report::new("A", ReportKind::FrontalArea { normal: [1.0, 0.0, 0.0] }), "cm²", 0.5, 5000.0),
        ] {
            let v = shown(&Report { display_unit: Some(unit.into()), ..r }, si);
            assert!(v.0 == unit && (v.1 - there).abs() < 1e-9 * there, "{v:?}");
        }
        // a field that is not kept in an SI unit: people that a room is too cold for in percent, smoke in the unit it was given in
        let of = |unit: &str| Report::new("f", ReportKind::Probe { at: [0.0; 3], quantity: ProbeQuantity::Speed, field: Some(fluidcraft_case::scene::FieldRef::new("Smoke")), at_part: None, field_unit: unit.into() });
        for (kept, unit, value, shown) in [("%", None, 12.0, 12.0), ("g/m3", None, 2.0, 2.0), ("g/m3", Some("kg/m3"), 2.0, 0.002), ("ppm", None, 3.0, 3.0), ("", Some("%"), 0.05, 5.0)] {
            let r = Report { display_unit: unit.map(String::from), ..of(kept) };
            assert_eq!(r.shown_unit(), unit.unwrap_or(kept));
            assert!((r.shown(value) - shown).abs() < 1e-12 * shown, "{kept} in {unit:?}: {}", r.shown(value));
        }
        // a field in % or g/m³ holds its values in that: they are shown as they are, whether you pick a unit or not
        let of = |field: &str, unit: &str, asked: Option<&str>| {
            let field = Some(fluidcraft_case::scene::FieldRef::new(field));
            let kind = ReportKind::Probe { at: [0.0; 3], quantity: ProbeQuantity::Speed, field, at_part: None, field_unit: unit.into() };
            Report { display_unit: asked.map(str::to_string), ..Report::new("p", kind) }
        };
        for asked in [None, Some("%")] {
            assert_eq!(shown(&of("Relative humidity", "%", asked), 45.0), ("%".to_string(), 45.0));
        }
        assert_eq!(shown(&of("Smoke density", "mg/m³", None), 1860.0), ("mg/m³".to_string(), 1860.0));
        let (unit, value) = shown(&of("Smoke density", "mg/m³", Some("g/m³")), 1500.0);
        assert!(unit == "g/m³" && (value - 1.5).abs() < 1e-12, "{value} {unit}");
        assert_eq!(display_units("N"), ["N", "kN", "MN"]);
        assert_eq!(display_units("m/s"), ["m/s", "km/h", "kn", "mph"]);
        assert_eq!(display_units("K"), ["K", "°C", "°F"]);
        // a unit of another kind (or none it knows) leaves the values in SI, with a warning and a fix
        let mut c = Case::default();
        for (unit, why) in [("m/s", "\"m/s\" is a speed, but its values are a force, in N"), ("furlong", "unknown unit")] {
            r.display_unit = Some(unit.into());
            assert_eq!(shown(&r, 1500.0), ("N".to_string(), 1500.0));
            assert!(display_problem(&none, &r).unwrap().contains(why), "{unit}");
        }
        r.display_unit = Some("m/s".into());
        c.reports.add(Report { name: "Drag in m/s".into(), ..r.clone() });
        let issue = c.issues().into_iter().find(|i| i.rule == "report.display_unit").expect("a warning");
        assert!(issue.message.contains("they are shown in N") && issue.fix.is_some(), "{}", issue.message);
        // the case file keeps it
        let mut kn = Report::force("Drag in kN", [1.0, 0.0, 0.0]);
        kn.display_unit = Some("kN".into());
        c.reports.add(kn.clone());
        let back = Case::from_toml(&c.to_toml().unwrap()).unwrap();
        assert_eq!(back.reports.by_name("Drag in kN"), Some(&kn));
        assert!(back.reports.by_name("Drag force").unwrap().display_unit.is_none());
    }

    /// 323.7 K is 50.5 °C, not 323.7 °C. What a report in kelvin gives may be a difference of two
    /// temperatures, though, which is as much in both: that one stays in kelvin.
    #[test]
    fn a_temperature_counts_from_the_zero_of_the_unit_it_is_shown_in() {
        use crate::reports::{SampleStat, SurfaceStat, VolumeStat, Window};
        use fluidcraft_case::scene::FieldRef;
        let of = |name: &str| FieldRef::new(name);
        let inside =
            |statistic, field: &str, unit: &str| Report::new("In", ReportKind::Volume { statistic, field: of(field), parts: vec!["Chip".into()], field_unit: unit.into() });
        let on = |statistic, field: &str| Report::new("On", ReportKind::Surface { statistic, field: of(field), parts: vec![], field_unit: "K".into() });
        let stat = |name: &str, of: &str, statistic| Report::new(name, ReportKind::Statistic { of: of.into(), statistic, window: Window::LastSamples(10), unit: "K".into() });
        let probe = Report::new("At", ReportKind::Probe { at: [0.0; 3], quantity: ProbeQuantity::Speed, field: Some(of("Temperature")), at_part: None, field_unit: "K".into() });
        let reports = ObjectList(vec![
            inside(VolumeStat::Maximum, "Temperature", "K"),
            on(SurfaceStat::AreaAverage, "Wall temperature"),
            probe,
            stat("Mean", "In", SampleStat::Mean),
            stat("Highest mean", "Mean", SampleStat::Maximum),
            // not a temperature, or not known to be one
            stat("Swing", "In", SampleStat::StandardDeviation),
            stat("Of the swing", "Swing", SampleStat::Mean),
            Report { name: "Of yours".into(), ..inside(VolumeStat::Maximum, "Rise", "K") },
            Report { name: "Added up".into(), ..inside(VolumeStat::VolumeIntegral, "Temperature", "K") },
            Report::new("Over the air", ReportKind::Expression { expression: "${In} - 293.15".into(), unit: "K".into(), parameters: vec![] }),
        ]);
        let shown = |r: &Report, unit: &str| shown_as(&reports, &Report { display_unit: Some(unit.into()), ..r.clone() });
        for (i, r) in reports.iter().enumerate() {
            let is = i < 5;
            assert_eq!(crate::reports::gives_temperatures(&reports.0, r), is, "{}", r.name);
            for (unit, there) in [("°C", 50.55), ("°F", 122.99)] {
                let s = shown(r, unit);
                if is {
                    assert!(s.unit == unit && (s.of(323.7) - there).abs() < 1e-9 && (s.si(there) - 323.7).abs() < 1e-9, "{}: {s:?}, {}", r.name, s.of(323.7));
                } else {
                    assert_eq!((s.unit.as_str(), s.of(30.55)), (&*r.unit(), 30.55), "{}", r.name);
                }
            }
        }
        // the case says why, and shows them in kelvin
        let mut c = Case { reports, ..Case::default() };
        for r in c.reports.0.iter_mut().filter(|r| ["In", "Over the air"].contains(&r.name.as_str())) {
            r.display_unit = Some("°C".into());
        }
        let of: Vec<CaseIssue> = c.issues().into_iter().filter(|i| i.rule == "report.display_unit").collect();
        assert!(of.len() == 1 && of[0].message.contains("\"Over the air\": \"°C\" has one number for a temperature") && of[0].message.contains("shown in K"), "{of:?}");
        // a field function of yours that is in °C is shown as it is
        let yours = inside(VolumeStat::VolumeAverage, "In Celsius", "°C");
        assert_eq!(shown_as(&c.reports, &yours), ShownAs::own("°C"));
    }

    fn sample(t: f64, fx: f64) -> Sample {
        Sample { step: (t * 100.0) as usize, time: t, force: [fx, 0.0, 0.0], moment: [0.0; 3], cd: 0.0, probes: Default::default(), loads: Default::default(), courant: [f64::NAN; 2], surface_stats: vec![] }
    }

    #[test]
    fn field_scenes_and_functions_round_trip_and_follow_renames() {
        use fluidcraft_case::scene::{ColorBy, ColorScaleSpec, Component, Displayer, FieldFunction, FieldRef, FieldScene, Shape};
        let mut c = Case::default();
        c.apply(Edit::AddFieldFunction { function: FieldFunction::new("Speed", "mag($Velocity)") }).unwrap();
        c.apply(Edit::AddFieldFunction { function: FieldFunction::new("Speed ratio", "$Speed / 20") }).unwrap();
        let section = Displayer::new(
            "Mid plane",
            Shape::Section { origin: [0.0; 3], normal: [0.0, 0.0, 1.0] },
            ColorBy::Field { field: FieldRef::component("Velocity", Component::X), scale: ColorScaleSpec::default() },
        );
        let mut scene = FieldScene::with(section);
        scene.displayers.push(Displayer::new("Fast", Shape::Isosurface { field: FieldRef::new("Speed"), value: 25.0 }, ColorBy::default()));
        let t = c.apply(Edit::AddScene { scene: Scene::new("Flow", SceneKind::Field(scene)) }).unwrap();
        assert_eq!(t.kind, Some(Kind::Scene));
        let back = Case::from_toml(&c.to_toml().unwrap()).unwrap();
        assert_eq!(back.scenes, c.scenes, "a field scene survives a save");
        assert_eq!(back.field_functions, c.field_functions);
        // renaming a field function follows it into scenes and other functions
        c.apply(Edit::Rename { kind: Kind::FieldFunction, name: "Speed".into(), new_name: "Flow speed".into() }).unwrap();
        assert_eq!(c.field_functions.by_name("Speed ratio").unwrap().expression, "${Flow speed} / 20");
        let SceneKind::Field(f) = &c.scenes.by_name("Flow").unwrap().kind else { panic!("field scene") };
        assert!(f.fields().contains(&"Flow speed"), "{:?}", f.fields());
        assert_eq!(node_path(Kind::FieldFunction, "Flow speed").0, "field_functions/Flow speed");
        // files without field functions still read
        let mut plain = Case::default();
        plain.field_functions = ObjectList::default();
        assert!(!plain.to_toml().unwrap().contains("field_functions"));
    }

    #[test]
    fn unique_names() {
        let mut c = Case::default();
        let i = c.reports.add(Report::force("Drag force", [1.0, 0.0, 0.0]));
        assert_eq!(c.reports.get(i).unwrap().name, "Drag force 2");
        let j = c.reports.duplicate(0).unwrap();
        assert_eq!(c.reports.get(j).unwrap().name, "Drag force copy");
        assert!(c.reports.check_name(0, "Lift force").is_err());
        assert!(c.reports.check_name(0, "  ").is_err());
        assert_eq!(c.reports.check_name(0, " Drag ").unwrap(), "Drag");
    }

    #[test]
    fn rename_updates_references() {
        let mut c = Case::default();
        c.stopping.add(StopCriterion::new(StopKind::Asymptotic { report: "Drag coefficient".into(), window: 0.1, tolerance: 1e-3, relative: false, start: 0.0, basis: Basis::Time }));
        let i = c.reports.find("Drag coefficient").unwrap();
        c.rename(Kind::Report, i, "Cd").unwrap();
        assert_eq!(c.monitors.get(0).unwrap().reports, vec!["Cd".to_string()]);
        assert!(matches!(&c.stopping.get(1).unwrap().kind, StopKind::Asymptotic { report, .. } if report == "Cd"));
        assert_eq!(c.stopping.get(1).unwrap().name, "Cd converged");
        // one you named yourself keeps its name, and so does one whose new name is taken
        c.rename(Kind::Stop, 1, "Mine").unwrap();
        c.rename(Kind::Report, i, "Drag").unwrap();
        assert_eq!(c.stopping.get(1).unwrap().name, "Mine");
        c.rename(Kind::Stop, 1, "Drag converged").unwrap();
        c.rename(Kind::Stop, 0, "Cd converged").unwrap();
        c.rename(Kind::Report, i, "Cd").unwrap();
        assert_eq!(c.stopping.iter().map(|x| x.name.as_str()).collect::<Vec<_>>(), ["Cd converged", "Drag converged"]);
        c.rename(Kind::Mesh, 0, "Fine lattice").unwrap();
        assert_eq!(c.solver.mesh, "Fine lattice");
        assert!(c.check().iter().all(|i| !i.error));
        // deleting a report drops it from plots
        let i = c.reports.find("Side force").unwrap();
        c.remove(Kind::Report, i);
        assert_eq!(c.monitors.get(1).unwrap().reports.len(), 2);
    }

    #[test]
    fn pressure_solver_round_trips_and_old_files_read_as_automatic() {
        use crate::linear_solver::{AmgCycle, AmgOptions, LinearSolver};
        // a case file written before the setting existed, and a default one, leave it out
        let c = Case::default();
        assert_eq!((c.solver.linear_solver, c.solver.amg), (LinearSolver::Auto, AmgOptions::default()));
        let text = c.to_toml().unwrap();
        assert!(!text.contains("linear_solver") && !text.contains("amg"), "{text}");
        let old = Case::from_toml(&text).unwrap();
        assert_eq!((old.solver.linear_solver, old.solver.amg), (LinearSolver::Auto, AmgOptions::default()));
        // set: written and read back
        let mut c = Case::default();
        c.solver.linear_solver = LinearSolver::Amg;
        c.solver.amg = AmgOptions { cycle: AmgCycle::F, pre_sweeps: 2, post_sweeps: 3, auto_min_cells: 123_456 };
        let text = c.to_toml().unwrap();
        assert!(text.contains("linear_solver = \"amg\""), "{text}");
        let back = Case::from_toml(&text).unwrap();
        assert_eq!(back.solver, c.solver);
        // only the cycle set: the other multigrid values keep their defaults
        let part = text.replace("pre_sweeps = 2", "").replace("post_sweeps = 3", "").replace("auto_min_cells = 123456", "");
        let back = Case::from_toml(&part).unwrap();
        assert_eq!((back.solver.amg.cycle, back.solver.amg.pre_sweeps, back.solver.amg.auto_min_cells), (AmgCycle::F, 1, 4_000));
    }

    #[test]
    fn round_trip_and_v1() {
        let mut c = Case::default();
        c.meshes.add(MeshSpec::new("Block", MeshKind::Polyhedral { source: PolySource::Block { cells: [40, 20, 20] } }));
        c.meshes.add(MeshSpec::new("Imported", MeshKind::Polyhedral { source: PolySource::file("/m/a.msh") }));
        c.stopping.add(StopCriterion { logic: Logic::And, ..StopCriterion::new(StopKind::WallTime { seconds: 600.0 }) });
        c.stopping.add(StopCriterion::new(StopKind::Asymptotic { report: "Drag coefficient".into(), window: 0.2, tolerance: 0.01, relative: true, start: 0.0, basis: Basis::Time }));
        c.reports.add(Report::new("Cl custom", ReportKind::ForceCoefficient { direction: [0.0, 0.0, 1.0], reference_area: RefArea::Value(0.5), reference_speed: None, reference_density: None }));
        c.scenes.add(Scene::new("Mesh", SceneKind::Mesh { mesh: "Block".into(), also: vec![] }));
        c.solver.method = SolverMethod::Lbm { collision: Collision::Cumulant, gpu: false };
        if let Some(m) = c.meshes.get_mut(0) {
            m.kind = MeshKind::Lattice { cells: 48 };
        }
        let text = c.to_toml().unwrap();
        let back = Case::from_toml(&text).unwrap();
        assert_eq!(back.meshes, c.meshes);
        assert_eq!(back.solver, c.solver);
        assert_eq!(back.stopping, c.stopping);
        assert_eq!(back.reports, c.reports);
        assert_eq!(back.monitors, c.monitors);
        assert_eq!(back.scenes, c.scenes);
        // the tunnel table stays in step, so older tools read the same run
        assert_eq!(back.tunnel.cells, 48);
        assert_eq!(back.tunnel.collision, Collision::Cumulant);

        let v1 = "fluidcraft_case = 1\n[tunnel]\nstl = \"p.stl\"\ncells = 20\nflow_throughs = 2.5\ncollision = \"cumulant\"\n";
        let c1 = Case::from_toml(v1).unwrap();
        assert_eq!(c1.lattice_cells(), Some(20));
        assert_eq!(c1.stopping.get(0).unwrap().kind, StopKind::FlowThroughs { passes: 2.5 });
        assert!(matches!(c1.solver.method, SolverMethod::Lbm { collision: Collision::Cumulant, gpu: true }));
        assert_eq!(c1.reports.len(), 4);
        assert!(Case::from_toml("fluidcraft_case = 99\n[tunnel]\n").is_err());
        // files written before the rename (FlowCraft) still open (rename-keep)
        let old = "flowcraft_case = 2\n[tunnel]\ncells = 20\n"; // rename-keep
        assert_eq!(Case::from_toml(old).unwrap().lattice_cells(), Some(20));
        assert_eq!(TunnelOpts::from_toml(old).unwrap().cells, 20);
        // a v2 file still loads as tunnel settings for older code paths
        assert_eq!(TunnelOpts::from_toml(&text).unwrap().cells, 48);
    }

    /// A path inside the folder is written relative to it, with `/`; one outside, one that climbs out with `..` and a
    /// relative one stay as they are, and the folder itself is `.`. A case opened through a relative path has
    /// relative paths that start with its folder: they are taken from the folder as that path gave it. The
    /// tunnel's parts are written relative too (the case-level test in model.rs covers the other paths).
    #[test]
    fn paths_in_a_folder_are_written_relative_to_it() {
        use crate::parts::{LengthUnit, Part, PartSource};
        let dir = std::env::temp_dir().join("fluidcraft-case-into-folder");
        let outside = std::env::temp_dir().join("fluidcraft-case-into-folder-elsewhere");
        let shown = Path::new("project");
        let climbing = dir.join("sub").join("..").join("a.stl");
        for (given, written) in [
            (dir.join("sub").join("a.stl"), PathBuf::from("sub/a.stl")),
            (dir.join("a.stl"), PathBuf::from("a.stl")),
            (dir.clone(), PathBuf::from(".")),
            (climbing.clone(), climbing),
            (outside.join("a.stl"), outside.join("a.stl")),
            (shown.join("sub").join("a.stl"), PathBuf::from("sub/a.stl")),
            (Path::new("sub").join("a.stl"), Path::new("sub").join("a.stl")),
            (PathBuf::new(), PathBuf::new()),
        ] {
            let mut p = given.clone();
            into_folder(&[dir.as_path(), shown], &mut p);
            assert_eq!(p, written, "{}", given.display());
        }
        // a bare file name has no folder to take relative paths from
        let mut p = dir.join("a.stl");
        into_folder(&[dir.as_path(), Path::new("")], &mut p);
        assert_eq!(p, Path::new("a.stl"));
        let mut p = PathBuf::from("a.stl");
        into_folder(&[dir.as_path(), Path::new("")], &mut p);
        assert_eq!(p, Path::new("a.stl"));
        let part = |name: &str, source: PartSource| Part { name: name.into(), source, placement: Default::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() };
        let mut f: CaseFile = toml::from_str(&Case::default().to_toml().unwrap()).unwrap();
        f.tunnel.parts = vec![
            part("Wing", PartSource::Parametric { design: dir.join("wing.scd"), parameters: Default::default(), bodies: vec![] }),
            part("Hull", PartSource::Discrete { file: dir.join("shapes").join("hull.stl"), unit: LengthUnit::M, solid: None }),
            part("Far", PartSource::Discrete { file: outside.join("far.stl"), unit: LengthUnit::M, solid: None }),
        ];
        f.relative_to(&[dir.as_path()]);
        let files: Vec<&PathBuf> = f.tunnel.parts.iter().filter_map(|p| match &p.source {
            PartSource::Parametric { design: path, .. } | PartSource::Discrete { file: path, .. } => Some(path),
            _ => None,
        }).collect();
        assert_eq!(files, [&PathBuf::from("wing.scd"), &Path::new("shapes").join("hull.stl"), &outside.join("far.stl")]);
    }

    #[test]
    fn checks() {
        let mut c = Case::default();
        assert!(c.check().is_empty());
        c.solver.method = SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst };
        let e: Vec<_> = c.check().into_iter().filter(|i| i.error).collect();
        assert_eq!(e.len(), 1, "{e:?}"); // the lattice mesh does not fit
        let mut c = Case::default();
        c.stopping.0[0].enabled = false;
        assert!(c.check().iter().any(|i| !i.error));
    }

    #[test]
    fn stopping() {
        let reports = Case::default().reports;
        let ctx = ReportContext::new(1.0, 1.0, 2.0, 1.0);
        let mut list = ObjectList::default();
        list.add(StopCriterion::new(StopKind::PhysicalTime { seconds: 1.0 }));
        list.add(StopCriterion::new(StopKind::FlowThroughs { passes: 2.0 }));
        assert_eq!(step_limit(&list, 0.01, 0.3), Some(60));
        let samples: Vec<Sample> = (0..=50).map(|k| sample(k as f64 * 0.02, if k < 30 { k as f64 } else { 30.0 + 0.001 * (k % 2) as f64 })).collect();
        let p = |step: usize, wall: f64, n: usize| Progress { step, time: samples[n - 1].time, wall, dt: 0.01, dt_varies: false, pass_time: 0.3, samples: &samples[..n], reports: &reports, ctx, residuals: &[] };
        assert_eq!(should_stop(&list, &p(59, 0.0, 30)), None);
        assert_eq!(should_stop(&list, &p(60, 0.0, 30)).as_deref(), Some("Flow-throughs"));

        // asymptotic: drag settles after t = 0.6; with a 0.3 s window it is met from t ≈ 0.9
        let mut a = ObjectList::default();
        a.add(StopCriterion::new(StopKind::Asymptotic { report: "Drag force".into(), window: 0.3, tolerance: 0.01, relative: false, start: 0.0, basis: Basis::Time }));
        assert_eq!(should_stop(&a, &p(0, 0.0, 40)), None);
        assert!(should_stop(&a, &p(0, 0.0, 51)).is_some());
        let mut late = a.clone();
        if let StopKind::Asymptotic { start, .. } = &mut late.0[0].kind {
            *start = 2.0;
        }
        assert_eq!(should_stop(&late, &p(0, 0.0, 51)), None);
        // coefficient uses ½ρU²A = 1
        assert!((reports.get(1).unwrap().value(&samples[10], &ctx) - 10.0).abs() < 1e-12);
        // a moment about a point 1 m along +Y of a force along +X through the origin: +Z
        let s = Sample { force: [1.0, 0.0, 0.0], moment: [0.0; 3], ..samples[0].clone() };
        assert!((Report::moment("M", [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]).value(&s, &ctx) - 1.0).abs() < 1e-12);
        let k = Report::new("CM", ReportKind::MomentCoefficient { axis: [0.0, 0.0, 2.0], about: [0.0, 1.0, 0.0], reference_area: RefArea::Auto, reference_length: Some(2.0), reference_speed: None, reference_density: None });
        assert!((k.value(&s, &ctx) - 0.5).abs() < 1e-12, "½ρU²AL = 2");

        // AND: both must hold
        let mut b = ObjectList::default();
        b.add(StopCriterion { logic: Logic::And, ..StopCriterion::new(StopKind::WallTime { seconds: 10.0 }) });
        b.add(StopCriterion { logic: Logic::And, ..a.get(0).unwrap().clone() });
        assert_eq!(should_stop(&b, &p(0, 5.0, 51)), None);
        assert!(should_stop(&b, &p(0, 11.0, 51)).is_some());
        assert_eq!(should_stop(&b, &p(0, 11.0, 40)), None);
        assert_eq!(step_limit(&b, 0.01, 0.3), None);
    }

    /// A statistic of a report takes its unit from it and follows its renames; one of a report
    /// the case does not have is refused. A stopping criterion takes a statistic's running values
    /// (and those of a report averaged over a window): a drag that swings by ±1 never settles,
    /// its mean over the last two samples does.
    #[test]
    fn statistics_follow_their_report_and_settle_where_it_wobbles() {
        use crate::reports::{SampleStat, Window};
        let stat = |name: &str, of: &str| Report::new(name, ReportKind::Statistic { of: of.into(), statistic: SampleStat::Mean, window: Window::LastSamples(2), unit: String::new() });
        let mut c = Case::default();
        c.apply(Edit::AddReport { report: stat("Mean drag", "Drag force") }).unwrap();
        assert_eq!(c.reports.by_name("Mean drag").unwrap().unit(), "N");
        c.apply(Edit::AddReport { report: Report { average_over: Some(Window::LastSamples(2)), ..Report::force("Drag, averaged", [1.0, 0.0, 0.0]) } }).unwrap();
        let e = c.apply(Edit::AddReport { report: stat("Odd", "Nothing") }).unwrap_err();
        assert!(e.contains("\"Nothing\", which is not a report of the case") && e.contains("\"Drag force\""), "{e}");
        // a second one of the same name is renamed before it is checked
        c.apply(Edit::AddReport { report: stat("Mean drag", "Mean drag") }).unwrap();
        assert!(matches!(&c.reports.by_name("Mean drag 2").unwrap().kind, ReportKind::Statistic { of, .. } if of == "Mean drag"));

        let ctx = ReportContext::new(1.0, 1.0, 2.0, 1.0);
        let samples: Vec<Sample> = (1..=40).map(|k| Sample { step: k, ..sample(0.1 * k as f64, 10.0 + if k % 2 == 0 { 1.0 } else { -1.0 }) }).collect();
        let met = |c: &Case, report: &str| {
            let p = Progress { step: 40, time: 4.0, wall: 0.0, dt: 0.1, dt_varies: false, pass_time: 1.0, samples: &samples, reports: &c.reports, ctx, residuals: &[] };
            StopCriterion::new(StopKind::Asymptotic { report: report.into(), window: 10.0, tolerance: 0.01, relative: true, start: 0.0, basis: Basis::Iterations }).met(&p)
        };
        assert!(!met(&c, "Drag force"));
        assert!(met(&c, "Mean drag"));
        assert!(met(&c, "Drag, averaged"));
        // the other criteria on a report take its values as the run goes too: the mean is 10 at
        // every sample, the drag 9 and 11 in turn
        let crit = |c: &Case, kind: StopKind| {
            let p = Progress { step: 40, time: 4.0, wall: 0.0, dt: 0.1, dt_varies: false, pass_time: 1.0, samples: &samples, reports: &c.reports, ctx, residuals: &[] };
            StopCriterion::new(kind).met(&p)
        };
        let below = |report: &str| StopKind::ReportLimit { report: report.into(), value: 10.5, above: false, start: 0.0, basis: Basis::Iterations };
        assert!(crit(&c, below("Mean drag")) && !crit(&c, below("Drag force")));
        let spread = |report: &str| StopKind::StandardDeviation { report: report.into(), samples: 5, below: 0.01, relative: true, start: 0.0, basis: Basis::Iterations };
        assert!(crit(&c, spread("Mean drag")) && !crit(&c, spread("Drag force")));
        let change = |report: &str| StopKind::RelativeChange { report: report.into(), samples: 5, below: 0.01, start: 0.0, basis: Basis::Iterations };
        assert!(crit(&c, change("Mean drag")) && !crit(&c, change("Drag force")));

        c.apply(Edit::Rename { kind: Kind::Report, name: "Drag force".into(), new_name: "Drag".into() }).unwrap();
        assert!(matches!(&c.reports.by_name("Mean drag").unwrap().kind, ReportKind::Statistic { of, .. } if of == "Drag"));
        assert!(c.issues().iter().all(|i| i.rule != "report.statistic_of_missing"));
        c.apply(Edit::Delete { kind: Kind::Report, name: "Drag".into() }).unwrap();
        assert!(c.issues().iter().any(|i| i.rule == "report.statistic_of_missing"));
    }

    /// A report the run took as it went (a probe added while it ran) has no values before: it
    /// settles over a window only when it has values all through it.
    #[test]
    fn a_report_settles_over_a_window_it_has_values_through() {
        let c = Case::default();
        let ctx = ReportContext::new(1.0, 1.0, 2.0, 1.0);
        let samples: Vec<Sample> = (1..=40).map(|k| Sample { step: k, ..sample(0.1 * k as f64, if k < 30 { f64::NAN } else { 10.0 }) }).collect();
        let settled = |window: f64| {
            let p = Progress { step: 40, time: 4.0, wall: 0.0, dt: 0.1, dt_varies: false, pass_time: 1.0, samples: &samples, reports: &c.reports, ctx, residuals: &[] };
            StopCriterion::new(StopKind::Asymptotic { report: "Drag force".into(), window, tolerance: 0.01, relative: false, start: 0.0, basis: Basis::Iterations }).met(&p)
        };
        assert!(settled(10.0));
        assert!(!settled(20.0), "half the window has no values");
    }

    /// A steady run made for the drag goes on while the lift is still on its way, however still the drag stands: a car
    /// with a steep rear was called done at a drag coefficient of 0.43, with its lift falling, and went on to 0.35.
    #[test]
    fn the_drag_has_settled_when_the_whole_force_has() {
        let c = Case::default();
        let ctx = ReportContext::new(1.0, 1.0, 2.0, 1.0);
        // the lift falls to 4 N, by 63 % of what is left in `slow` iterations, and the side force sways by 1.7 % of the force
        let force = |k: usize, slow: f64| [10.0, 0.09 * (0.2 * k as f64).sin(), 4.0 + 6.0 * (-(k as f64) / slow).exp()];
        let first_of = |slow: f64, report: &str, tolerance: f64, relative: bool, basis: Basis| {
            let samples: Vec<Sample> = (1..=2000).map(|k| Sample { step: k, force: force(k, slow), ..sample(k as f64, 10.0) }).collect();
            let kind = StopKind::Asymptotic { report: report.into(), window: 100.0, tolerance, relative, start: 200.0, basis };
            (1..=2000).find(|n| {
                let samples = &samples[..*n];
                let p = Progress { step: *n, time: *n as f64, wall: 0.0, dt: 1.0, dt_varies: false, pass_time: 1.0, samples, reports: &c.reports, ctx, residuals: &[] };
                StopCriterion::new(kind.clone()).met(&p)
            })
        };
        let first = |report: &str, tolerance: f64, relative: bool, basis: Basis| first_of(100.0, report, tolerance, relative, basis);
        // how far the lift falls over the last `over` iterations before `n`, as a share of the drag
        let falls = |slow: f64, n: usize, over: usize| (force(n - over, slow)[2] - force(n, slow)[2]) / 10.0;
        // a lift that keeps falling may move by half of what one that sways may
        let n = first("Drag force", 0.005, true, Basis::Iterations).unwrap();
        assert!(falls(100.0, n, 100) <= 0.01 && falls(100.0, n - 2, 100) > 0.01, "{n}: {}", falls(100.0, n, 100));
        assert!(first("Drag coefficient", 0.01, true, Basis::Iterations).unwrap() < n, "a looser one is met before");
        // and in a long run also over its last fifth, which is what the advice on it goes by
        let n = first_of(400.0, "Drag force", 0.005, true, Basis::Iterations).unwrap();
        assert!(n > 1500 && falls(400.0, n, 100) < 0.005 && falls(400.0, n, n / 5) < 0.0102, "{n}: {}", falls(400.0, n, n / 5));
        // an absolute variation is of that report alone, and so is a criterion on simulated time
        assert_eq!(first("Drag force", 0.05, false, Basis::Iterations), Some(200));
        assert_eq!(first("Drag force", 0.005, true, Basis::Time), Some(200));
        // and a criterion says what it waits for
        let within = |name: &str| c.rest_within(name, 0.005);
        assert_eq!((within("Drag force").as_str(), within("Frontal area X").as_str()), (" and the rest of the force within 2 % (1 % while it keeps rising or falling)", ""));
    }

    /// 1 % of 324 K is 3.2 K, a tenth of what the part had warmed up by. A relative change of a
    /// temperature is a share of how far it has gone from the one the flow starts at.
    #[test]
    fn a_temperature_settles_by_how_far_it_has_gone() {
        let mut c = Case::default();
        c.reports.add(Report::highest_temperature("Chip"));
        c.reports.add(Report::force("Drag force", [1.0, 0.0, 0.0]));
        let hot = c.reports.by_name("Highest temperature of Chip").unwrap();
        let (name, key) = (hot.name.clone(), hot.solver_key().unwrap());
        // from 20 °C up by 32 K, by 63 % of what is left in 25 iterations
        let warm = |k: usize| 325.15 - 32.0 * (-(k as f64) / 25.0).exp();
        let samples: Vec<Sample> = (1..=400).map(|k| Sample { step: k, surface_stats: vec![(key, warm(k))], ..sample(k as f64, 10.0) }).collect();
        let first = |ctx: ReportContext, kind: StopKind| {
            let c = &c;
            let samples = &samples;
            (1..=400).find(|n| {
                let p =
                    Progress { step: *n, time: *n as f64, wall: 0.0, dt: 1.0, dt_varies: false, pass_time: 1.0, samples: &samples[..*n], reports: &c.reports, ctx, residuals: &[] };
                StopCriterion::new(kind.clone()).met(&p)
            })
        };
        let (cold, ctx) = (ReportContext::new(1.0, 1.0, 2.0, 1.0), ReportContext::new(1.0, 1.0, 2.0, 1.0).starting_at(Some(293.15)));
        let settled = || StopKind::Asymptotic { report: name.clone(), window: 100.0, tolerance: 0.01, relative: true, start: 0.0, basis: Basis::Iterations };
        // over the last 100 iterations by 0.32 K at most: then it has 0.005 K left to go
        let n = first(ctx, settled()).unwrap();
        assert!(warm(n) - warm(n - 100) <= 0.01 * (warm(n) - 293.15) + 0.01 && (200..230).contains(&n), "{n}");
        // counted from absolute zero, as in a run without heat, a change of over 3 K would do
        assert!(first(cold, settled()).unwrap() < 165);
        let spread = StopKind::StandardDeviation { report: name.clone(), samples: 50, below: 0.005, relative: true, start: 0.0, basis: Basis::Iterations };
        let change = StopKind::RelativeChange { report: name.clone(), samples: 5, below: 1e-3, start: 0.0, basis: Basis::Iterations };
        for kind in [spread, change] {
            assert!(first(ctx, kind.clone()).unwrap() > first(cold, kind.clone()).unwrap() + 40, "{kind:?}");
        }
        // one that hardly changes settles too, and an absolute change is what it was
        let still: Vec<Sample> = (1..=150).map(|k| Sample { surface_stats: vec![(key, 293.15 + 0.005 * (k % 2) as f64)], ..samples[k - 1].clone() }).collect();
        let p = Progress { step: 150, time: 150.0, wall: 0.0, dt: 1.0, dt_varies: false, pass_time: 1.0, samples: &still, reports: &c.reports, ctx, residuals: &[] };
        assert!(StopCriterion::new(settled()).met(&p));
        let by = |tolerance: f64| {
            StopCriterion::new(StopKind::Asymptotic { report: name.clone(), window: 100.0, tolerance, relative: false, start: 0.0, basis: Basis::Iterations }).met(&p)
        };
        assert!(by(0.006) && !by(0.004));
    }

    /// A residual limit stops a steady run once the residuals it watches are below it; steady
    /// runs count iterations, so time limits do not apply to them.
    #[test]
    fn residual_limits_and_steady_runs() {
        use fluidcraft_case::Residual;
        let reports = Case::default().reports;
        let ctx = ReportContext::new(1.0, 1.0, 2.0, 1.0);
        let samples = vec![sample(1.0, 1.0)];
        let res = |v: &[(&str, f64)]| v.iter().map(|(f, x)| Residual { field: f.to_string(), value: *x }).collect::<Vec<_>>();
        let all = StopCriterion::new(StopKind::Residual { equations: vec![], below: 1e-5 });
        assert_eq!(all.name, "Residual limit");
        assert_eq!(all.kind.describe(), "every residual below 1e-5");
        let k = StopCriterion::new(StopKind::Residual { equations: vec!["k".into(), "omega".into()], below: 1e-4 });
        assert_eq!(k.kind.describe(), "residuals of k, omega below 1e-4");
        let met = |c: &StopCriterion, r: &[Residual]| c.met(&Progress { step: 1, time: 1.0, wall: 0.0, dt: 1.0, dt_varies: false, pass_time: f64::INFINITY, samples: &samples, reports: &reports, ctx, residuals: r });
        let r = res(&[("Ux", 1e-6), ("p", 2e-6), ("k", 3e-5), ("omega", 5e-5)]);
        assert!(!met(&all, &r), "k is not below 1e-5 yet");
        assert!(met(&k, &r));
        assert!(met(&all, &res(&[("Ux", 1e-6), ("k", 9e-6)])));
        // none reported yet (a run in time sends none), or a NaN: not met
        assert!(!met(&all, &[]));
        assert!(!met(&all, &res(&[("Ux", f64::NAN)])));
        assert!(!met(&StopCriterion::new(StopKind::Residual { equations: vec!["energy".into()], below: 1.0 }), &r));
        assert_eq!(all.step_limit(1.0, f64::INFINITY), None);
        // what each kind of run checks
        let time = StopKind::PhysicalTime { seconds: 0.5 };
        assert!(!time.applies_to(RunKind::Steady) && time.applies_to(RunKind::Transient) && time.applies_to(RunKind::Lattice));
        assert!(all.kind.applies_to(RunKind::Steady) && !all.kind.applies_to(RunKind::Transient) && !all.kind.applies_to(RunKind::Lattice));
        let mut list = ObjectList::default();
        list.add(StopCriterion::new(time.clone()));
        list.add(all.clone());
        assert!(limits_run(&list, RunKind::Lattice) && !limits_run(&list, RunKind::Steady));
        assert_eq!(applicable(&list, RunKind::Steady).iter().map(|c| c.name.as_str()).collect::<Vec<_>>(), ["Residual limit"]);
        list.add(StopCriterion::new(StopKind::WallTime { seconds: 60.0 }));
        assert!(limits_run(&list, RunKind::Steady));
        assert_eq!(StopKind::Steps { steps: 1 }.not_applicable(RunKind::Steady), None);
        assert!(time.not_applicable(RunKind::Steady).unwrap().contains("iterations"));
    }

    /// The Mesh scene shows the mesh the runs use, also when another solver brings another one. A
    /// scene of a mesh they did not use, and one that shows several, stay as they are.
    #[test]
    fn the_mesh_scene_follows_the_solvers_mesh() {
        let shown = |c: &Case, scene: &str| match &c.scenes.by_name(scene).unwrap().kind {
            SceneKind::Mesh { mesh, .. } => mesh.clone(),
            k => panic!("{k:?}"),
        };
        let mut c = Case::starting(TunnelOpts::default());
        assert_eq!((c.solver.mesh.as_str(), shown(&c, "Mesh").as_str()), ("Automated mesh", "Automated mesh"));
        c.scenes.add(Scene::new("The lattice", SceneKind::Mesh { mesh: "Lattice".into(), also: vec![] }));
        c.scenes.add(Scene::new("Both", SceneKind::Mesh { mesh: "Automated mesh".into(), also: vec!["Lattice".into()] }));
        c.apply(Edit::SetSolver { method: SolverMethod::Lbm { collision: Collision::Trt, gpu: true } }).unwrap();
        assert_eq!((c.solver.mesh.as_str(), shown(&c, "Mesh").as_str()), ("Lattice", "Lattice"));
        assert_eq!((shown(&c, "The lattice").as_str(), shown(&c, "Both").as_str()), ("Lattice", "Automated mesh"));
    }

    /// Switching to a steady finite-volume solver brings its residual limit and maximum steps,
    /// as STAR-CCM+ brings its automatic criteria; switching back takes them away unless you
    /// changed them. The check says which criteria that you set a steady run does not use, and that
    /// a steady run with no limit stops at the safety limit.
    #[test]
    fn steady_runs_get_their_criteria() {
        let mut c = Case::default();
        let names = |c: &Case| c.stopping.iter().map(|s| s.name.clone()).collect::<Vec<_>>();
        assert_eq!(names(&c), ["Flow-throughs"]);
        let steady = SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst };
        c.apply(Edit::SetSolver { method: steady.clone() }).unwrap();
        assert_eq!(names(&c), ["Flow-throughs", "Residual limit", "Maximum steps"]);
        assert_eq!(c.stopping.get(1).unwrap().kind, StopKind::Residual { equations: vec![], below: 1e-5 });
        assert_eq!(c.stopping.get(2).unwrap().kind, StopKind::Steps { steps: 2000 });
        // the flow-throughs do not apply: no word of those every case has from its start; others are told as a tip with a
        // fix, and nothing warns that no criterion limits the run
        assert!(!c.issues().iter().any(|i| i.rule.starts_with("stopping.")), "{:?}", c.issues());
        let mut five = c.clone();
        five.stopping.0[0].kind = StopKind::FlowThroughs { passes: 5.0 };
        let i = five.issues();
        let unused = i.iter().find(|i| i.rule == "stopping.not_applicable").expect("flow-throughs unused");
        assert_eq!((unused.node.0.as_str(), unused.severity), ("stopping/Flow-throughs", Severity::Info));
        assert!(!i.iter().any(|i| i.rule == "stopping.no_limit"), "{i:?}");
        // again: nothing doubles
        c.apply(Edit::SetSolver { method: steady }).unwrap();
        assert_eq!(names(&c).len(), 3);
        // without maximum steps the safety limit stops the run, and the check offers the criterion
        let mut capped = c.clone();
        capped.stopping.0.retain(|s| s.name != "Maximum steps");
        let w = capped.issues().into_iter().find(|i| i.rule == "stopping.no_limit").expect("no limit");
        assert!(w.message.contains("2000"), "{}", w.message);
        let fix = w.fix.unwrap();
        assert_eq!((fix.label.as_str(), fix.params["criterion"]["type"].as_str()), ("Also stop after 2000 iterations", Some("steps")));
        // back to the lattice: the criteria as FluidCraft made them go, a changed one stays
        let mut changed = c.clone();
        changed.stopping.0[1].kind = StopKind::Residual { equations: vec![], below: 1e-6 };
        for (case, left) in [(&mut c, vec!["Flow-throughs"]), (&mut changed, vec!["Flow-throughs", "Residual limit"])] {
            case.apply(Edit::SetSolver { method: SolverMethod::Lbm { collision: Collision::Cumulant, gpu: true } }).unwrap();
            assert_eq!(names(case), left);
        }
        // a residual limit on the lattice is not used
        assert!(changed.issues().iter().any(|i| i.rule == "stopping.not_applicable" && i.node.0 == "stopping/Residual limit"));
        // a steady case that limits its steps already gets no maximum steps of its own
        let mut c = Case::default();
        c.stopping.add(StopCriterion::new(StopKind::Steps { steps: 300 }));
        c.apply(Edit::SetSolver { method: SolverMethod::FvDensity { flux: GasFlux::default(), time: TimeScheme::Steady } }).unwrap();
        assert_eq!(names(&c), ["Flow-throughs", "Maximum steps", "Residual limit"]);
        // stopping.add without a name takes its kind's
        let t = c.apply(Edit::AddStop { criterion: StopCriterion { name: String::new(), ..StopCriterion::new(StopKind::WallTime { seconds: 60.0 }) } }).unwrap();
        assert_eq!(t.name, "Wall-clock time");
        let e: Edit = serde_json::from_value(json!({"command": "stopping.add", "criterion": {"type": "residual", "below": 1e-4, "equations": ["k"]}})).unwrap();
        assert_eq!(c.apply(e).unwrap().name, "Residual limit 2");
    }

    /// "Stop when converged" counts what the run counts: a steady run's window is in
    /// iterations, one default everywhere; a run in time's in seconds of half a flow-through.
    /// The check warns when the window holds fewer than ten samples, and its fix widens it.
    #[test]
    fn convergence_windows_count_what_the_run_counts() {
        let steady = converged_default("Cd", RunKind::Steady, Some(0.3));
        assert_eq!(steady, StopKind::Asymptotic { report: "Cd".into(), window: 100.0, tolerance: 0.002, relative: true, start: 200.0, basis: Basis::Iterations });
        assert_eq!(steady.describe(), "Cd varies ≤ 0.002 (relative) over 100 iterations");
        // half a flow-through, after the first one, to two digits
        let StopKind::Asymptotic { window, start, basis, .. } = converged_default("Cd", RunKind::Transient, Some(0.1234)) else { unreachable!() };
        assert_eq!((window, start, basis), (0.062, 0.12, Basis::Time));
        let StopKind::Asymptotic { window, start, .. } = converged_default("Cd", RunKind::Lattice, None) else { unreachable!() };
        assert_eq!((window, start), (0.5, 1.0));
        assert_eq!((two_digits(1234.0), two_digits_up(0.0123), two_digits_up(0.01), times_ten_to(12.0, -3)), (1200.0, 0.013, 0.01, 0.012));
        // left out (0): the run's defaults; what was given stays
        let bare = StopKind::Asymptotic { report: "Cd".into(), window: 0.0, tolerance: 0.0, relative: false, start: 0.0, basis: Basis::Time };
        assert_eq!(bare.clone().with_defaults(RunKind::Steady, None), steady);
        let own = StopKind::Asymptotic { report: "Cd".into(), window: 50.0, tolerance: 0.0, relative: false, start: 10.0, basis: Basis::Iterations };
        assert_eq!(
            own.with_defaults(RunKind::Steady, None),
            StopKind::Asymptotic { report: "Cd".into(), window: 50.0, tolerance: 0.002, relative: true, start: 10.0, basis: Basis::Iterations }
        );
        // a window in iterations counts samples by step, whatever their time (0.1 s apart here)
        let reports = Case::default().reports;
        let ctx = ReportContext::new(1.0, 1.0, 2.0, 1.0);
        let samples: Vec<Sample> = (1..=40).map(|k| Sample { step: k, ..sample(0.1 * k as f64, if k < 20 { k as f64 } else { 20.0 }) }).collect();
        let met = |kind: StopKind, n: usize| {
            let p = Progress { step: n, time: samples[n - 1].time, wall: 0.0, dt: 0.1, dt_varies: false, pass_time: 1.0, samples: &samples[..n], reports: &reports, ctx, residuals: &[] };
            StopCriterion::new(kind).met(&p)
        };
        let ten = StopKind::Asymptotic { report: "Drag force".into(), window: 10.0, tolerance: 0.01, relative: true, start: 0.0, basis: Basis::Iterations };
        assert!(!met(ten.clone(), 25), "iterations 15 to 25 still change");
        assert!(met(ten.clone(), 30));
        // the same window in seconds is a hundred samples: not covered yet
        let StopKind::Asymptotic { report, window, tolerance, relative, start, .. } = ten.clone() else { unreachable!() };
        assert!(!met(StopKind::Asymptotic { report, window, tolerance, relative, start, basis: Basis::Time }, 40));

        // the check: a steady window of 5 iterations is too short; its fix is the default
        let mut c = Case::default();
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::Laminar } }).unwrap();
        let short = StopKind::Asymptotic { report: "Drag force".into(), window: 5.0, tolerance: 0.002, relative: true, start: 200.0, basis: Basis::Iterations };
        c.stopping.add(StopCriterion { name: "Settled".into(), ..StopCriterion::new(short) });
        let w = c.issues().into_iter().find(|i| i.rule == "stopping.window_short").expect("too short");
        assert_eq!((w.node.0.as_str(), w.severity), ("stopping/Settled", Severity::Warning));
        assert!(w.message.contains("over 5 iterations, fewer than 10"), "{}", w.message);
        let fix = w.fix.unwrap();
        assert_eq!(fix.label, "Judge it over 100 iterations from iteration 200, within 0.2 %");
        let fixed: StopCriterion = serde_json::from_value(fix.params["object"].clone()).unwrap();
        let drag = converged_default("Drag force", RunKind::Steady, None);
        assert_eq!((fixed.name.as_str(), fixed.kind.clone()), ("Settled", drag.clone()));
        let i = c.stopping.find("Settled").unwrap();
        c.stopping.0[i] = fixed;
        assert!(!c.issues().iter().any(|i| i.rule == "stopping.window_short"));
        // to a run in time and back: the window in iterations stays (it counts time steps then);
        // a window in seconds becomes the steady default on the way to a steady run
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::Laminar } }).unwrap();
        assert_eq!(c.stopping.by_name("Settled").unwrap().kind, drag);
        let i = c.stopping.find("Settled").unwrap();
        c.stopping.0[i].kind = converged_default("Drag force", RunKind::Transient, Some(0.2));
        // 0.1 s of 0.05 s time steps: two samples
        c.setup.physics.0[0].time_step = fluidcraft_case::Resolved::user(0.05);
        let w = c.issues().into_iter().find(|i| i.rule == "stopping.window_short").expect("two time steps");
        assert!(w.message.contains("over 2 time steps"), "{}", w.message);
        let fix = w.fix.unwrap();
        assert_eq!(fix.label, "Widen the window to 0.5 s");
        c.setup.physics.0[0].time_step = fluidcraft_case::Resolved::user(0.001);
        assert!(!c.issues().iter().any(|i| i.rule == "stopping.window_short"));
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::Laminar } }).unwrap();
        assert_eq!(c.stopping.by_name("Settled").unwrap().kind, drag);
    }

    /// A case file from before 0.10 stopped its steady runs at a hidden residual limit and
    /// iteration limit: opening it shows them as criteria, once.
    #[test]
    fn old_steady_cases_show_their_hidden_criteria() {
        let mut c = Case::default();
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::Laminar } }).unwrap();
        c.stopping = [StopCriterion::new(StopKind::FlowThroughs { passes: 3.0 })].into_iter().collect();
        let text = c.to_toml().unwrap();
        assert!(text.contains("criteria_shown = true"), "{text}");
        let mut back = Case::from_toml(&text).unwrap();
        assert!(back.show_hidden_criteria().is_empty(), "a file from now shows its rules already");
        assert_eq!(back.stopping.len(), 1);
        // the same file from before: the two rules become criteria, and say so
        let old = text.replace("criteria_shown = true\n", "");
        let mut back = Case::from_toml(&old).unwrap();
        assert!(!back.solver.criteria_shown);
        let notes = back.show_hidden_criteria();
        assert_eq!(notes.len(), 1, "{notes:?}");
        assert!(notes[0].contains("Residual limit") && notes[0].contains("every residual below 1e-5") && notes[0].contains("2000 steps"), "{}", notes[0]);
        assert_eq!(back.stopping.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(), ["Flow-throughs", "Residual limit", "Maximum steps"]);
        assert!(back.show_hidden_criteria().is_empty(), "once");
        // a criterion deleted since stays deleted
        back.stopping.0.retain(|s| s.name != "Residual limit");
        let mut again = Case::from_toml(&back.to_toml().unwrap()).unwrap();
        assert!(again.show_hidden_criteria().is_empty());
        assert!(again.stopping.find("Residual limit").is_none());
        // an old steady case with its own step limit gets only the residual limit
        let mut own = Case::from_toml(&old.replace("type = \"flow_throughs\"\npasses = 3.0", "type = \"steps\"\nsteps = 500")).unwrap();
        assert_eq!(own.stopping.get(0).unwrap().kind, StopKind::Steps { steps: 500 });
        own.show_hidden_criteria();
        assert_eq!(own.stopping.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(), ["Flow-throughs", "Residual limit"]);
        // an old lattice case has nothing hidden
        let mut lbm = Case::from_toml(&Case::default().to_toml().unwrap().replace("criteria_shown = true\n", "")).unwrap();
        assert!(lbm.show_hidden_criteria().is_empty());
        // an old steady case's convergence window in "seconds" counted iterations, and says so
        let mut c = Case::from_toml(&old).unwrap();
        c.stopping.add(StopCriterion::new(StopKind::Asymptotic { report: "Drag force".into(), window: 100.0, tolerance: 0.002, relative: true, start: 200.0, basis: Basis::Time }));
        let mut back = Case::from_toml(&c.to_toml().unwrap().replace("criteria_shown = true\n", "")).unwrap();
        back.show_hidden_criteria();
        assert_eq!(back.stopping.by_name("Drag force converged").unwrap().kind, converged_default("Drag force", RunKind::Steady, None));
    }

    /// New plots of a steady run count iterations, as a steady run has no time; runs in time
    /// plot against the physical time.
    #[test]
    fn plots_of_steady_runs_count_iterations() {
        assert_eq!(XAxis::of_run(RunKind::Steady), XAxis::Step);
        assert_eq!(XAxis::of_run(RunKind::Transient), XAxis::Time);
        assert_eq!(XAxis::of_run(RunKind::Lattice), XAxis::Time);
    }

    /// A finite-volume run in time gets "Maximum inner iterations" and "Inner residuals below":
    /// they end its time steps, never the run (also as "and" criteria), apply to no other kind
    /// of run, and go when the case turns steady.
    #[test]
    fn inner_iteration_criteria_end_time_steps_not_runs() {
        let mut c = Case::default();
        let transient = SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::Laminar };
        c.apply(Edit::SetSolver { method: transient.clone() }).unwrap();
        let names = |c: &Case| c.stopping.iter().map(|s| s.name.clone()).collect::<Vec<_>>();
        assert_eq!(names(&c), ["Flow-throughs", "Maximum inner iterations", "Inner residuals below"]);
        assert_eq!(inner_iterations(&c.stopping), (MAX_INNER_ITERATIONS, INNER_RESIDUAL_LIMIT));
        assert_eq!(c.stopping.get(1).unwrap().kind.describe(), "at most 20 inner iterations a time step");
        // the fewest iterations and the largest limit of those switched on
        c.stopping.add(StopCriterion::new(StopKind::MaxInnerIterations { iterations: 5 }));
        c.stopping.0[2].enabled = false;
        assert_eq!(inner_iterations(&c.stopping), (5, 0.0), "without a residual limit a time step takes them all");
        let ctx = ReportContext::new(1.0, 1.0, 1.0, 1.0);
        let reports = ObjectList::default();
        let p = Progress { step: 1, time: 1.0, wall: 100.0, dt: 1.0, dt_varies: false, pass_time: f64::INFINITY, samples: &[], reports: &reports, ctx, residuals: &[] };
        let mut and = c.stopping.clone();
        for s in and.0.iter_mut() {
            s.logic = Logic::And;
        }
        and.0[0].enabled = false;
        and.add(StopCriterion { logic: Logic::And, ..StopCriterion::new(StopKind::WallTime { seconds: 10.0 }) });
        assert_eq!(should_stop(&and, &p).as_deref(), Some("Wall-clock time"), "the inner criteria are no part of an \"and\"");
        // with only the inner criteria switched on nothing ends the run, and the check says so
        c.stopping.0[0].enabled = false;
        assert_eq!(should_stop(&c.stopping, &p), None);
        assert!(c.issues().iter().any(|i| i.rule == "stopping.none"), "{:?}", c.issues());
        // steady runs and the lattice do not use them, and a steady case drops the automatic ones
        let k = StopKind::MaxInnerIterations { iterations: 20 };
        assert!(k.applies_to(RunKind::Transient) && !k.applies_to(RunKind::Steady) && !k.applies_to(RunKind::Lattice));
        assert!(k.not_applicable(RunKind::Lattice).unwrap().contains("lattice"));
        c.stopping.0[2].enabled = true;
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::Laminar } }).unwrap();
        assert!(!names(&c).contains(&"Inner residuals below".to_string()), "{:?}", names(&c));
        assert!(!names(&c).contains(&"Maximum inner iterations".to_string()), "{:?}", names(&c));
        assert!(names(&c).contains(&"Maximum inner iterations 2".to_string()), "yours stays: {:?}", names(&c));
        // a case file from before ended its time steps at these rules without showing them:
        // opening it adds them, once
        let mut c = Case::default();
        c.apply(Edit::SetSolver { method: transient }).unwrap();
        c.stopping = [StopCriterion::new(StopKind::PhysicalTime { seconds: 2.0 })].into_iter().collect();
        let mut old = Case::from_toml(&c.to_toml().unwrap().replace("criteria_shown = true\n", "")).unwrap();
        let notes = old.show_hidden_criteria();
        assert!(notes.len() == 1 && notes[0].contains("\"Maximum inner iterations\" (at most 20 inner iterations a time step)"), "{notes:?}");
        assert_eq!(names(&old), ["Physical time", "Maximum inner iterations", "Inner residuals below"]);
        assert!(old.show_hidden_criteria().is_empty());
    }

    #[test]
    fn edits() {
        let mut c = Case::default();
        let t = c.apply(Edit::AddReport { report: Report::force("Drag force", [1.0, 0.0, 0.0]) }).unwrap();
        // a display unit of another kind is refused
        let speed = Report { display_unit: Some("m/s".into()), ..Report::force("In m/s", [1.0, 0.0, 0.0]) };
        assert!(c.apply(Edit::AddReport { report: speed }).unwrap_err().contains("a speed"));
        assert_eq!(t.name, "Drag force 2");
        c.apply(Edit::Rename { kind: Kind::Report, name: "Drag force 2".into(), new_name: "Fx".into() }).unwrap();
        c.apply(Edit::SetMonitorReports { name: "Force monitor".into(), reports: vec!["Fx".into()] }).unwrap();
        assert!(c.apply(Edit::SetMonitorReports { name: "Force monitor".into(), reports: vec!["nope".into()] }).is_err());
        assert!(c.apply(Edit::Delete { kind: Kind::Mesh, name: "Lattice".into() }).is_err());
        // switching to FV adds a suitable mesh and uses it; switching back returns to the lattice
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst } }).unwrap();
        assert_eq!(c.solver.mesh, "Automated mesh");
        assert_eq!(c.meshes.len(), 2);
        c.apply(Edit::SetSolver { method: SolverMethod::Lbm { collision: Collision::Cumulant, gpu: true } }).unwrap();
        assert_eq!(c.solver.mesh, "Lattice");
        c.apply(Edit::Delete { kind: Kind::Mesh, name: "Lattice".into() }).unwrap();
        assert_eq!(c.solver.mesh, "Automated mesh");
        assert!(c.check().iter().any(|i| i.error));

        // stable JSON form
        let e = Edit::Rename { kind: Kind::Report, name: "Fx".into(), new_name: "Drag".into() };
        let j = serde_json::to_string(&e).unwrap();
        assert_eq!(j, r#"{"command":"object.rename","kind":"report","name":"Fx","new_name":"Drag"}"#);
        assert_eq!(serde_json::from_str::<Edit>(&j).unwrap(), e);
        let add = Edit::AddStop { criterion: StopCriterion::new(StopKind::Steps { steps: 100 }) };
        let back: Edit = serde_json::from_str(&serde_json::to_string(&add).unwrap()).unwrap();
        assert_eq!(back, add);
        assert_eq!(back.id(), "stopping.add");
    }

    #[test]
    fn issues_carry_nodes_and_fixes() {
        let mut c = Case::default();
        c.stopping.0[0].enabled = false;
        let i = c.issues();
        assert_eq!(i.len(), 1);
        assert_eq!(i[0].node.0, "stopping");
        let fix = i[0].fix.clone().unwrap();
        assert_eq!(fix.command, "stopping.enable");
        // applying the fix as an edit clears the issue
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        c.apply(serde_json::from_value(p).unwrap()).unwrap();
        assert!(c.issues().is_empty());

        // FV on the lattice: the mesh fix names the FV mesh; that one waits for the mesher,
        // and switching back to LBM clears everything
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst } }).unwrap();
        c.apply(Edit::UseMesh { mesh: "Lattice".into() }).unwrap();
        // (a steady run does not use the tunnel's flow-throughs, which is no problem)
        let problems = |c: &Case| c.issues().into_iter().filter(|i| i.severity != Severity::Info).collect::<Vec<_>>();
        assert!(c.issues().iter().all(|i| i.is_error()));
        let i = problems(&c);
        assert!(i.iter().all(|i| i.is_error()));
        assert_eq!(i[0].node.0, "meshes/Lattice");
        assert_eq!(i[0].fix.as_ref().unwrap().params, json!({"mesh": "Automated mesh"}));
        let f = i[0].fix.clone().unwrap();
        let mut p = f.params;
        p["command"] = json!(f.command);
        c.apply(serde_json::from_value(p).unwrap()).unwrap();
        assert!(problems(&c).is_empty(), "the automated mesh runs: {:?}", c.issues());
        c.apply(Edit::SetSolver { method: SolverMethod::Lbm { collision: Collision::Trt, gpu: true } }).unwrap();
        assert!(c.issues().is_empty(), "{:?}", c.issues());

        // a plot that shows a deleted report
        c.reports.remove(c.reports.find("Side force").unwrap());
        c.monitors.0[1].reports.push("Gone".into());
        let i = c.issues();
        assert_eq!(i[0].node.0, "plots/Force monitor");
        assert_eq!(i[0].fix.as_ref().unwrap().params["reports"], json!(["Drag force", "Lift force"]));
        assert_eq!(CaseIssue::status(&i, &"plots".into()), Some(Severity::Warning));
    }

    /// A mesh of blocks is the box round the parts, and a mesh from a file has the surfaces of the file: what the setup binds
    /// to other surfaces is an error where the run would stop, and a warning where it would go on without it.
    #[test]
    fn what_names_a_surface_that_the_mesh_has_not_is_said_before_the_run() {
        use fluidcraft_case::setup::SetupEdit;
        let mut c = Case::default();
        let part = c.setup.surfaces().into_iter().find(|s| !s.starts_with("domain/")).expect("the default case has a part");
        let on = |c: &mut Case, edit: serde_json::Value| {
            let e: SetupEdit = serde_json::from_value(edit.clone()).unwrap_or_else(|e| panic!("{edit}: {e}"));
            c.setup.apply(e).unwrap_or_else(|e| panic!("{edit}: {e}"));
        };
        let region = c.setup.regions.get(0).unwrap().name.clone();
        let physics = c.setup.regions.get(0).unwrap().physics.clone();
        // (the solver brings its automated mesh)
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Transient, turbulence: RansModel::Laminar } }).unwrap();
        on(&mut c, json!({"command": "physics.set", "name": physics, "time": "transient", "turbulence": "laminar"}));
        c.meshes.add(MeshSpec::new("Block", MeshKind::Polyhedral { source: PolySource::Block { cells: [8, 4, 4] } }));
        let surface = |name: &str| MeshSurface { name: name.into(), kind: "wall".into(), faces: 10, x_extent: None };
        let mut file = PolySource::file("/m/channel.msh");
        if let PolySource::File { surfaces, .. } = &mut file {
            *surfaces = vec![surface("cylinder"), surface("domain/z-")];
        }
        c.meshes.add(MeshSpec::new("Channel", MeshKind::Polyhedral { source: file }));
        c.setup.mesh_surfaces = c.imported_surfaces();

        // everything that names surfaces, each on `s`, with its rule and whether the run stops
        type User = (&'static str, bool, fn(&str, &str, &str) -> Vec<serde_json::Value>);
        let users: [User; 7] = [
            ("fsi.surface_not_in_mesh", true, |s, _, _| {
                let structure = json!({"model": "spring_mount", "mass": 1.0, "free": [false, true, false], "stiffness": [0.0, 100.0, 0.0], "damping": [0.0, 0.0, 0.0]});
                vec![json!({"command": "fsi.add", "fsi": {"name": "Springs", "surfaces": [s], "structure": structure}})]
            }),
            ("periodic.surface_not_in_mesh", true, |s, r, _| {
                vec![json!({"command": "periodic.add", "region": r, "pair": {"name": "Pair", "side_a": [s], "side_b": [s], "transform": {"type": "translation"}}})]
            }),
            ("solid.surface_not_in_mesh", true, |s, _, _| {
                let shape = json!({"type": "thin_wall", "surfaces": [s], "thickness": 0.01, "outside": {"type": "adiabatic"}});
                vec![json!({"command": "solid.add", "solid": {"name": "Shell", "material": "Steel", "shape": shape}})]
            }),
            ("injector.surface_not_in_mesh", true, |s, _, c| {
                vec![
                    json!({"command": "particles.set", "physics": c, "particles": {}}),
                    json!({"command": "injector.add", "injector": {"name": "Dust", "shape": {"type": "surface", "boundary": s}, "density": 2000.0, "diameter": {"type": "fixed", "diameter": 1e-4}}}),
                ]
            }),
            ("acoustics.surface_not_in_mesh", false, |s, _, _| vec![json!({"command": "acoustics.source", "name": "Walls", "source": {"type": "walls", "surfaces": [s]}})]),
            ("acoustics.surface_not_in_mesh", false, |s, _, _| {
                let all = s.split_once('/').map_or(s.to_string(), |(part, _)| format!("{part}/*"));
                vec![json!({"command": "acoustics.source", "name": "Walls", "source": {"type": "walls", "surfaces": [all]}})]
            }),
            ("body.surface_not_in_mesh", false, |s, _, c| {
                let motion = json!({"type": "free", "dofs": [true, true, true, true, true, true]});
                vec![
                    json!({"command": "physics.set", "name": c, "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air", "compressible_gas": false}}),
                    json!({"command": "body.add", "body": {"name": "Boat", "surfaces": [s], "mass": 10.0, "cg": [0.0, 0.0, 0.0], "inertia": [1.0, 1.0, 1.0], "motion": motion}}),
                ]
            }),
        ];
        for (rule, stops, edits) in users {
            let said = |mesh: &str, surface: &str| {
                let mut c = c.clone();
                c.apply(Edit::UseMesh { mesh: mesh.into() }).unwrap();
                for e in edits(surface, &region, &physics) {
                    on(&mut c, e);
                }
                let all = c.issues();
                let unknown: Vec<&CaseIssue> = all.iter().filter(|i| ["_unknown", "_missing"].iter().any(|end| i.rule.ends_with(end)) && i.message.contains(surface)).collect();
                assert!(unknown.is_empty(), "{surface} is a surface of the case: {unknown:?}");
                all.into_iter().find(|i| i.rule == rule)
            };
            // the block and the file have not the part, which the automated mesh has
            for mesh in ["Block", "Channel"] {
                let i = said(mesh, &part).unwrap_or_else(|| panic!("{rule} on {mesh}"));
                assert_eq!(i.is_error(), stops, "{i:?}");
                assert!(i.message.starts_with(&format!("mesh \"{mesh}\" has no surface \"")), "{i:?}");
                assert_eq!(i.fix.as_ref().map(|f| (f.command.as_str(), f.params.clone())), Some(("solver.use_mesh", json!({"mesh": "Automated mesh"}))), "{i:?}");
            }
            assert!(said("Automated mesh", &part).is_none(), "{rule}");
            // the file has its own, which no other mesh has: no mesh to change to
            assert!(said("Channel", "cylinder").is_none(), "{rule}");
            let i = said("Block", "cylinder").unwrap_or_else(|| panic!("{rule} on the block"));
            assert!(i.fix.is_none() && i.hint.is_some(), "{i:?}");
            // and a side of the domain is a surface of the block
            assert!(said("Block", "domain/z-").is_none(), "{rule}");
        }
        // a part that conducts heat meets no flow on the block, which the run would only note
        let mut heat = c.clone();
        heat.apply(Edit::UseMesh { mesh: "Block".into() }).unwrap();
        let name = part.split_once('/').unwrap().0;
        on(&mut heat, json!({"command": "solid.add", "solid": {"name": "Core", "material": "Steel", "shape": {"type": "part", "part": name}}}));
        let i = heat.issues().into_iter().find(|i| i.rule == "solid.surface_not_in_mesh").expect("the solid's surface is not in the block");
        assert!(!i.is_error() && i.message.contains("no heat goes between the two"), "{i:?}");
    }

    #[test]
    fn axis_names() {
        assert_eq!(axis_name([2.0, 0.0, 0.0]), Some("+X"));
        assert_eq!(axis_name([0.0, 0.0, -1.0]), Some("−Z"));
        assert_eq!(axis_name([1.0, 1.0, 0.0]), None);
    }

    #[test]
    fn surface_patterns() {
        assert!(surface_matches("Wing/top", "Wing/top"));
        assert!(!surface_matches("Wing/top", "Wing/top2"));
        assert!(surface_matches("Wing/*", "Wing/Body1/F1:top"));
        assert!(!surface_matches("Wing/*", "Mast/side"));
        assert!(surface_matches("*", "anything"));
        assert!(surface_matches("*/F3:deck", "Hull/Body1/F3:deck"));
        assert!(surface_matches("Hull/*deck*", "Hull/Body1/F3:deck_aft"));
        assert!(!surface_matches("a*a", "a"), "the pieces may not overlap");
        assert!(surface_matches("a*a", "aa"));
        assert!(surface_matches("a*b*c", "a-b-b-c"));
        assert!(!surface_matches("a*b*c", "a-c-b"));
    }

    #[test]
    fn reports_on_named_surfaces() {
        use fluidcraft_case::solver::SurfaceLoad;
        let loads = [
            SurfaceLoad { surface: "Wing/top".into(), force: [1.0, 0.0, 2.0], moment: [0.0, 0.5, 0.0], ..Default::default() },
            SurfaceLoad { surface: "Wing/bottom".into(), force: [0.5, 0.0, 3.0], moment: [0.0, -0.25, 0.0], ..Default::default() },
            SurfaceLoad { surface: "Mast/side".into(), force: [4.0, 0.0, 0.0], moment: [0.0, 0.0, 1.0], ..Default::default() },
        ];
        let on_wing = |r: Report| Report { surfaces: vec!["Wing/*".into()], ..r };
        let wing_drag = on_wing(Report::force("Wing drag", [1.0, 0.0, 0.0]));
        let spec = wing_drag.surface_load().unwrap();
        assert_eq!(spec.value(&loads), Some(1.5));
        // a pattern that matches nothing gives no value; a surface two patterns match counts once
        assert_eq!(SurfaceLoadSpec { surfaces: vec!["Keel/*".into()], ..spec.clone() }.value(&loads), None);
        assert_eq!(SurfaceLoadSpec { surfaces: vec!["Wing/*".into(), "Wing/top".into()], ..spec.clone() }.value(&loads), Some(1.5));
        // −0 and 0 are the same direction, so a force and its coefficient still share a slot
        assert_eq!(SurfaceLoadSpec { load: LoadKind::Force { direction: [1.0, -0.0, 0.0] }, ..spec.clone() }.key(), spec.key());
        // the wing's moment about the Y axis through p = (0, 0, 1): M_0 = (0, 0.25, 0) and
        // p × F = (0, 0, 1) × (1.5, 0, 5) = (0, 1.5, 0), so M_p = M_0 − p × F = −1.25 about Y
        let pitch = on_wing(Report::moment("Wing pitch", [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]));
        assert!((pitch.surface_load().unwrap().value(&loads).unwrap() + 1.25).abs() < 1e-12);

        // a force and its coefficient share a slot; a probe takes no surfaces
        let mut reports = ObjectList::default();
        reports.add(wing_drag);
        reports.add(on_wing(Report::coefficient("Wing Cd", [1.0, 0.0, 0.0])));
        reports.add(pitch);
        reports.add(Report::force("Drag", [1.0, 0.0, 0.0]));
        reports.add(on_wing(Report::new("Probe", ReportKind::Probe { at: [0.0; 3], quantity: ProbeQuantity::Speed, field: None, at_part: None, field_unit: String::new() })));
        let specs = surface_load_specs(&reports);
        assert_eq!(specs.len(), 2, "{specs:?}");
        let values: Vec<f64> = specs.iter().map(|s| s.value(&loads).unwrap()).collect();
        let s = Sample { force: [5.5, 0.0, 5.0], loads: Sample::load_slots(&specs, &values), ..sample(0.0, 0.0) };
        // ½ ρ U² A = ½ · 2 · 1 · 0.5 = 0.5
        let ctx = ReportContext::new(2.0, 1.0, 0.5, 1.0);
        let v = |n: &str| reports.by_name(n).unwrap().value(&s, &ctx);
        assert_eq!(v("Wing drag"), 1.5);
        assert_eq!(v("Wing Cd"), 3.0);
        assert!((v("Wing pitch") + 1.25).abs() < 1e-12);
        assert_eq!(v("Drag"), 5.5, "on the whole part as before");
        // a sample without them (a solver with no forces per surface): no value
        assert!(reports.by_name("Wing drag").unwrap().value(&sample(0.0, 5.5), &ctx).is_nan());
    }

    #[test]
    fn surfaces_are_written_only_when_there_are_some() {
        let mut c = Case::default();
        c.reports.add(Report { surfaces: vec!["Part/*".into()], ..Report::force("Part drag", [1.0, 0.0, 0.0]) });
        let text = c.to_toml().unwrap();
        assert!(text.contains("surfaces = [\"Part/*\"]"), "{text}");
        let back = Case::from_toml(&text).unwrap();
        assert_eq!(back.reports.by_name("Part drag").unwrap().surfaces, ["Part/*"]);
        assert!(back.reports.by_name("Drag force").unwrap().surfaces.is_empty());
        assert!(!toml::to_string(&Report::force("Drag", [1.0, 0.0, 0.0])).unwrap().contains("surfaces"));
    }

    #[test]
    fn surface_reports_on_the_lattice() {
        let issues = |c: &Case| -> Vec<CaseIssue> { c.issues().into_iter().filter(|i| i.rule.starts_with("report.")).collect() };
        let mut c = Case::default();
        c.reports.add(Report { surfaces: vec!["Part/*".into()], ..Report::force("Part drag", [1.0, 0.0, 0.0]) });
        // the lattice solver gives forces per surface: a report on the part's surfaces is fine
        assert!(matches!(c.solver.method, SolverMethod::Lbm { .. }));
        assert!(issues(&c).is_empty(), "{:?}", issues(&c));

        // a pattern that names no surface of the part; the message lists the part's surfaces
        c.reports.add(Report { surfaces: vec!["Wnig/*".into()], ..Report::force("Typo", [1.0, 0.0, 0.0]) });
        let i = issues(&c);
        assert_eq!(i.len(), 1, "{i:?}");
        assert_eq!((i[0].rule.as_str(), i[0].node.0.as_str()), ("report.surface_unknown", "reports/Typo"));
        assert!(i[0].message.contains("\"Wnig/*\"") && i[0].message.contains("the part's surfaces are Part/"), "{}", i[0].message);

        // the domain's walls are the finite-volume mesh's patches: the lattice has no loads on them
        c.reports.add(Report { surfaces: vec!["domain/x-".into()], ..Report::force("Inlet", [1.0, 0.0, 0.0]) });
        let i = issues(&c);
        assert_eq!(i.len(), 2, "{i:?}");
        assert!(i.iter().any(|i| i.rule == "report.surface_unknown" && i.message.contains("\"Inlet\"") && i.message.contains("\"domain/x-\"")), "{i:?}");

        // more different loads than a sample carries: the lattice carries as many as the finite-volume solver
        for k in 0..MAX_SURFACE_REPORTS {
            c.reports.add(Report { surfaces: vec!["Part/*".into()], ..Report::force(&format!("F{k}"), [1.0, k as f64 + 1.0, 0.0]) });
        }
        let i = issues(&c);
        assert!(i.iter().any(|i| i.rule == "report.too_many_surface_reports"), "{i:?}");
        // the rule that asked for the finite-volume solver and its fix are gone
        assert!(issues(&c).iter().all(|i| i.rule != "report.surfaces_need_fv" && !i.message.contains("finite-volume")), "{:?}", issues(&c));

        // the finite-volume solver: the domain's walls are surfaces of the case, until a pattern names none
        let mut c = Case::default();
        c.reports.add(Report { surfaces: vec!["Part/*".into()], ..Report::force("Part drag", [1.0, 0.0, 0.0]) });
        c.apply(Edit::SetSolver { method: SolverMethod::FvRans { time: TimeScheme::Steady, turbulence: RansModel::KOmegaSst } }).unwrap();
        c.apply(Edit::UseMesh { mesh: "Automated mesh".into() }).unwrap();
        assert!(issues(&c).is_empty(), "{:?}", issues(&c));
        c.reports.add(Report { surfaces: vec!["domain/x-".into()], ..Report::force("Inlet", [1.0, 0.0, 0.0]) });
        assert!(issues(&c).is_empty(), "{:?}", issues(&c));
        c.reports.add(Report { surfaces: vec!["Wnig/*".into()], ..Report::force("Typo", [1.0, 0.0, 0.0]) });
        let i = issues(&c);
        assert_eq!(i.len(), 1, "{i:?}");
        assert_eq!(i[0].rule, "report.surface_unknown");
        assert!(i[0].message.contains("\"Wnig/*\""), "{}", i[0].message);

        // a boundary's name is a patch name of an imported mesh only
        c.reports.add(Report { surfaces: vec!["Tunnel sides".into()], ..Report::force("Sides", [1.0, 0.0, 0.0]) });
        assert!(c.issues().iter().any(|i| i.rule == "report.surface_unknown" && i.message.contains("\"Sides\"")), "{:?}", c.issues());

        // more different loads than a sample carries
        for k in 0..MAX_SURFACE_REPORTS {
            c.reports.add(Report { surfaces: vec!["Part/*".into()], ..Report::force(&format!("F{k}"), [1.0, k as f64, 0.0]) });
        }
        assert!(c.issues().iter().any(|i| i.rule == "report.too_many_surface_reports"));
    }

    #[test]
    fn reports_on_surfaces_follow_a_renamed_part() {
        let mut c = Case::default();
        c.reports.add(Report { surfaces: vec!["Part/*".into(), "Partly/x".into(), "*/deck".into()], ..Report::force("D", [1.0, 0.0, 0.0]) });
        c.rename_part_surfaces("Part", "Hull");
        assert_eq!(c.reports.by_name("D").unwrap().surfaces, ["Hull/*", "Partly/x", "*/deck"]);
        // and so do the boundaries on them
        assert_eq!(c.setup.regions.get(0).unwrap().boundaries.by_name("Part surface").unwrap().surfaces, ["Hull/surface"]);
    }

    #[test]
    fn a_non_newtonian_fluid_asks_for_the_finite_volume_solver() {
        let mut c = Case::default();
        assert!(matches!(c.solver.method, SolverMethod::Lbm { .. }));
        let rule = |c: &Case| c.issues().into_iter().find(|i| i.rule == "solver.non_newtonian_lbm");
        assert!(rule(&c).is_none(), "a Newtonian fluid runs anywhere");
        c.setup.physics.0[0].phases = fluidcraft_case::setup::Phases::Single { material: "Blood".into() };
        let i = rule(&c).expect("blood on the lattice Boltzmann solver");
        assert!(i.is_error() && i.message.contains("\"Blood\""), "{}", i.message);
        assert_eq!(i.fix.unwrap().command, "solver.set");
        c.solver.method = SolverMethod::FvRans { time: TimeScheme::default(), turbulence: RansModel::default() };
        assert!(rule(&c).is_none());
    }

    /// A lattice run says which zones it leaves out of the flow, and not of those it takes.
    #[test]
    fn a_zone_the_lattice_leaves_out_is_said() {
        use fluidcraft_case::zones::PhysicsZone;
        let mut c = Case::default();
        assert!(matches!(c.solver.method, SolverMethod::Lbm { .. }));
        let disk = json!({ "type": "cylinder", "centre": [0, 0, 0], "axis": [1, 0, 0], "radius": 0.5, "length": 0.1 });
        for (name, model) in [
            ("Told", json!({ "type": "actuator_disk", "thrust": 5.0 })),
            ("Fan", json!({ "type": "fan", "curve": [{ "flow": 0.0, "pressure_rise": 20.0 }] })),
            ("Lime", json!({ "type": "vegetation" })),
            ("Blades", json!({ "type": "actuator_disk", "mode": "blade_element" })),
            ("Turbine", json!({ "type": "actuator_line", "rpm": 100.0 })),
        ] {
            let z: PhysicsZone = serde_json::from_value(json!({ "name": name, "shape": disk, "model": model })).unwrap_or_else(|e| panic!("{name}: {e}"));
            c.setup.regions.0[0].zones.add(z);
        }
        let said = |c: &Case| c.issues().into_iter().filter(|i| i.rule == "solver.zone_lattice").collect::<Vec<_>>();
        let v = said(&c);
        assert_eq!(v.iter().map(|i| i.node.to_string()).collect::<Vec<_>>(), ["regions/Tunnel/zones/Blades", "regions/Tunnel/zones/Turbine"]);
        assert!(v.iter().all(|i| !i.is_error() && i.fix.as_ref().unwrap().command == "solver.set"));
        assert!(v[0].message.contains("a propeller disk on blade elements") && v[0].hint.as_deref().unwrap().contains("open-water curve"), "{v:?}");
        c.solver.method = SolverMethod::FvRans { time: TimeScheme::default(), turbulence: RansModel::default() };
        assert!(said(&c).is_empty());
    }

    /// A report below or above a value, its standard deviation over the last samples, its
    /// relative change from sample to sample: STAR-CCM+'s Minimum, Maximum and Standard
    /// Deviation criteria and Fluent's convergence conditions.
    #[test]
    fn report_limits_standard_deviation_and_relative_change_stop_runs() {
        let reports = Case::default().reports;
        let ctx = ReportContext::new(1.0, 1.0, 2.0, 1.0);
        // a drag force that falls from 20 by one an iteration and holds at 1 from iteration 20
        let samples: Vec<Sample> = (1..=40).map(|k| Sample { step: k, ..sample(0.1 * k as f64, if k < 20 { 21.0 - k as f64 } else { 1.0 }) }).collect();
        let met = |kind: &StopKind, n: usize| {
            let p = Progress { step: n, time: samples[n - 1].time, wall: 0.0, dt: 0.1, dt_varies: false, pass_time: 1.0, samples: &samples[..n], reports: &reports, ctx, residuals: &[] };
            StopCriterion::new(kind.clone()).met(&p)
        };
        let (drag, it) = ("Drag force".to_string(), Basis::Iterations);
        let below = StopKind::ReportLimit { report: drag.clone(), value: 5.0, above: false, start: 0.0, basis: it };
        assert!(!met(&below, 16) && met(&below, 17), "4 < 5 at iteration 17");
        let late = StopKind::ReportLimit { report: drag.clone(), value: 5.0, above: false, start: 30.0, basis: it };
        assert!(!met(&late, 29) && met(&late, 30), "not checked before iteration 30");
        let above = StopKind::ReportLimit { report: drag.clone(), value: 15.0, above: true, start: 0.0, basis: it };
        assert!(met(&above, 5) && !met(&above, 6));
        let sd = StopKind::StandardDeviation { report: drag.clone(), samples: 10, below: 0.01, relative: true, start: 0.0, basis: it };
        assert!(!met(&sd, 28) && met(&sd, 29), "the last ten samples hold at 1 from iteration 29");
        let rc = StopKind::RelativeChange { report: drag.clone(), samples: 5, below: 1e-6, start: 0.0, basis: it };
        assert!(!met(&rc, 24) && met(&rc, 25), "five changes of nothing from iteration 25");
        assert_eq!([below.default_name(), above.default_name(), sd.default_name(), rc.default_name()], ["Drag force below", "Drag force above", "Drag force standard deviation", "Drag force relative change"]);
        assert_eq!(below.describe(), "Drag force below 5");
        assert_eq!(late.describe(), "Drag force below 5, from 30 iterations");
        // FluidCraft's suggestion for a steady run: checked from iteration 200, as "converged"
        let StopKind::StandardDeviation { samples, below, relative, start, basis, .. } = report_criterion("standard_deviation", "Cd", RunKind::Steady, None).unwrap() else { unreachable!() };
        assert_eq!((samples, below, relative, start, basis), (100, 0.001, true, 200.0, it));
        assert!(report_criterion("nonsense", "Cd", RunKind::Steady, None).is_none());

        // they follow a renamed report; Enable all and Disable all switch every criterion
        let mut c = Case::default();
        c.stopping.add(StopCriterion::new(sd.clone()));
        c.apply(Edit::Rename { kind: Kind::Report, name: drag.clone(), new_name: "Fx".into() }).unwrap();
        assert_eq!(c.stopping.iter().last().unwrap().kind.report(), Some("Fx"));
        c.apply(Edit::EnableAllStops { enabled: false }).unwrap();
        assert!(c.stopping.iter().all(|c| !c.enabled));
        c.apply(Edit::EnableAllStops { enabled: true }).unwrap();
        assert!(c.stopping.iter().all(|c| c.enabled));
        assert_eq!(Edit::EnableAllStops { enabled: true }.id(), "stopping.enable_all");
    }

    #[test]
    fn a_melting_material_asks_for_the_finite_volume_solver_in_time() {
        let mut c = Case::default();
        let rule = |c: &Case| c.issues().into_iter().find(|i| i.rule == "solver.phase_change_fv");
        assert!(rule(&c).is_none());
        c.setup.materials.add(fluidcraft_case::phase_change::gallium());
        c.setup.physics.0[0].phases = fluidcraft_case::setup::Phases::Single { material: "Gallium".into() };
        let i = rule(&c).expect("gallium on the lattice Boltzmann solver");
        assert!(i.is_error() && i.message.contains("\"Gallium\""), "{}", i.message);
        let fix = i.fix.unwrap();
        c.apply(Edit::SetSolver { method: serde_json::from_value(fix.params["method"].clone()).unwrap() }).unwrap();
        assert!(rule(&c).is_none());
        assert_eq!(c.setup.physics.0[0].time, fluidcraft_case::setup::Time::Transient);
    }

    /// The text of a case file: with `reports` as its reports (or the standard ones when `None`) and with `monitors` as
    /// its plots (or none when `None`).
    fn file_text(reports: Option<&[&str]>, monitors: Option<Vec<Monitor>>) -> String {
        let mut f: CaseFile = toml::from_str(&Case::default().to_toml().unwrap()).unwrap();
        f.reports = reports.map(|names| names.iter().map(|n| Report::force(n, [1.0, 0.0, 0.0])).collect());
        f.monitors = monitors.map(|m| m.into_iter().collect());
        toml::to_string(&f).unwrap()
    }

    fn plots(c: &Case) -> Vec<(String, Vec<String>)> {
        c.monitors.iter().map(|m| (m.name.clone(), m.reports.clone())).collect()
    }

    fn missing_report_warnings(c: &Case) -> Vec<String> {
        c.issues().into_iter().filter(|i| i.rule == "plot.report_missing").map(|i| i.message).collect()
    }

    #[test]
    fn a_file_with_reports_and_no_plots_gets_standard_plots_of_its_reports() {
        // reports and no plots: each standard plot keeps the reports that exist, one left with none goes, the residual plot stays
        let c = Case::from_toml(&file_text(Some(&["Drag force", "Lift force", "Wing area"]), None)).unwrap();
        assert_eq!(c.reports.len(), 3);
        assert_eq!(
            plots(&c),
            vec![("Force monitor".to_string(), vec!["Drag force".to_string(), "Lift force".to_string()]), ("Residuals".to_string(), vec![])],
        );
        assert!(c.monitors.iter().any(|m| m.residuals));
        assert!(missing_report_warnings(&c).is_empty(), "{:?}", missing_report_warnings(&c));

        // the reports the file has, none of the standard plots' reports among them: only the residual plot is left
        let c = Case::from_toml(&file_text(Some(&["Pressure drop"]), None)).unwrap();
        assert_eq!(plots(&c), vec![("Residuals".to_string(), vec![])]);
        assert!(missing_report_warnings(&c).is_empty());

        // all the standard reports in the file: the plots are the standard ones
        let standard = Case::default();
        let names: Vec<&str> = standard.reports.iter().map(|r| r.name.as_str()).collect();
        let c = Case::from_toml(&file_text(Some(&names), None)).unwrap();
        assert_eq!(c.monitors, standard.monitors);
    }

    #[test]
    fn plots_a_file_gives_are_kept_as_written() {
        // reports and plots: the plots stay as they are, also one that shows a report the file does not have (the check says so)
        let mine = vec![Monitor::of("Mine", &["Drag force", "Nowhere"]), Monitor::of("Empty", &[]), Monitor::residual_plot()];
        let c = Case::from_toml(&file_text(Some(&["Drag force", "Lift force"]), Some(mine.clone()))).unwrap();
        assert_eq!(c.monitors.iter().cloned().collect::<Vec<_>>(), mine);
        let w = missing_report_warnings(&c);
        assert_eq!(w.len(), 1, "{w:?}");
        assert!(w[0].contains("\"Mine\"") && w[0].contains("\"Nowhere\""), "{w:?}");
        // plots and no reports: the standard reports, the plots as written
        let c = Case::from_toml(&file_text(None, Some(vec![Monitor::of("Mine", &["Side force"])]))).unwrap();
        assert_eq!(c.reports, Case::default().reports);
        assert_eq!(plots(&c), vec![("Mine".to_string(), vec!["Side force".to_string()])]);
    }

    #[test]
    fn a_file_with_neither_reports_nor_plots_has_the_standard_ones() {
        let c = Case::from_toml(&file_text(None, None)).unwrap();
        let standard = Case::default();
        assert_eq!(c.reports, standard.reports);
        assert_eq!(c.monitors, standard.monitors);
        assert_eq!(c.monitors.len(), 3);
        assert!(missing_report_warnings(&c).is_empty());
    }

    #[test]
    fn the_example_studies_give_no_missing_report_warnings() {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/parts");
        for f in ["ball_study.fluidcraft.toml", "wing_study.fluidcraft.toml"] {
            let c = Case::load(&dir.join(f)).unwrap();
            assert!(missing_report_warnings(&c).is_empty(), "{f}: {:?}", missing_report_warnings(&c));
        }
    }
}
