// SPDX-License-Identifier: AGPL-3.0-or-later
//! Fluid–structure interaction (FSI): a structure carried by wall surfaces of the flow. The
//! fluid's pressure and friction on those surfaces load the structure, the structure deforms,
//! and the surfaces and the mesh around them move with it (mesh morphing). The coupling runs
//! in `fluidcraft-fsi`; this is its case contract: the [`FsiCoupling`] object (STAR-CCM+:
//! "fluid–structure interaction coupling" with a "morpher"; Fluent: "System Coupling" with
//! "dynamic mesh: smoothing"), its structural model, coupling scheme and morphing settings,
//! and the set-up checks.
//!
//! Old case files have no `fsi` list and load unchanged.

use crate::issue::{Issue, NodePath};
use crate::objects::named;
use crate::provenance::Provenance;
use crate::setup::{Body, BodyMotion, BoundaryKind, Phases, Provenanced, Setup};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::path::PathBuf;

/// One structure coupled to the flow.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct FsiCoupling {
    pub name: String,
    /// Wall surfaces the structure carries, "<part>/<surface>": the fluid's pressure and
    /// friction on them load the structure, and they move with it ("FSI interface", "wetted
    /// surface").
    pub surfaces: Vec<String>,
    /// What the structure is and how it responds.
    pub structure: Structure,
    /// Once per time step (explicit, "loose", "one-way per step") or iterated until loads and
    /// motion agree (implicit, "strong").
    #[serde(default)]
    pub coupling: CouplingScheme,
    /// How the implicit iterations are sped up and kept stable.
    #[serde(default)]
    pub acceleration: Acceleration,
    /// Relaxation factor of the first iteration of each step (Aitken, IQN-ILS) or of every
    /// iteration (constant relaxation), 0 to 1.
    #[serde(default = "default_relaxation")]
    pub relaxation: f64,
    /// The coupling has converged when the change of the structure's displacement over an
    /// iteration is below this share of the displacement.
    #[serde(default = "default_tolerance")]
    pub tolerance: f64,
    /// Most coupling iterations per time step.
    #[serde(default = "default_max_iterations")]
    pub max_iterations: usize,
    /// Flow iterations per coupling iteration (transient), or between two exchanges (steady).
    #[serde(default = "default_flow_iterations")]
    pub flow_iterations: usize,
    /// IQN-ILS: earlier time steps whose iterations it keeps learning from (0: this step only;
    /// 2 to 8 often saves a third of the iterations when the flow changes slowly).
    #[serde(default)]
    pub reuse_steps: usize,
    /// How loads and displacements pass between the fluid's faces and the structure's nodes.
    #[serde(default)]
    pub mapping: Mapping,
    /// How the mesh follows the moving surfaces.
    #[serde(default)]
    pub morphing: Morphing,
    /// A point on the structure whose displacement is recorded every step (m, as built); the
    /// beam's tip when not given.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub monitor_point: Option<[f64; 3]>,
    #[serde(default)]
    pub provenance: Provenance,
}

fn default_relaxation() -> f64 {
    0.5
}
fn default_tolerance() -> f64 {
    1e-4
}
fn default_max_iterations() -> usize {
    20
}
fn default_flow_iterations() -> usize {
    10
}

/// Once per step or iterated.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum CouplingScheme {
    /// One exchange per time step: the flow sees the structure where it is predicted to be,
    /// and the structure takes the flow's loads once. Cheap; only stable for structures much
    /// heavier than the fluid they move (steel in air).
    Explicit,
    /// Loads and displacements are exchanged until they agree, every time step.
    #[default]
    Implicit,
}

/// How the implicit coupling iterations are relaxed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Acceleration {
    /// A fixed relaxation factor (`relaxation`).
    Constant,
    /// Aitken's Δ² method: the factor adapts every iteration (Küttler & Wall 2008). Enough when
    /// the structure is much heavier than the fluid it moves.
    Aitken,
    /// Interface quasi-Newton with an approximation of the inverse Jacobian from a least-squares
    /// model (Degroote, Bathe & Vierendeels 2009): fewest iterations, and converges where the
    /// fluid's added mass is large (light structures in water).
    #[default]
    IqnIls,
}

/// How loads and displacements pass between the fluid's faces and a structure known at nodes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Mapping {
    /// Radial basis functions over the nearest nodes, exact for straight-line (linear)
    /// displacement: smooth, and the loads keep their total force and moment.
    #[default]
    Rbf,
    /// Each face goes to its nearest node: keeps the total force, not the moment.
    Nearest,
}

/// Mesh morphing settings ("Morpher" in STAR-CCM+, "smoothing" in Fluent's dynamic mesh).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
#[serde(default)]
pub struct Morphing {
    /// Support radius of the radial basis functions, m: how far from the moving surfaces the
    /// mesh deforms. None: three times the size of the moving surfaces.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub radius: Option<f64>,
    /// Most control points; above it the points that matter most are picked (greedy).
    pub max_points: usize,
    /// Error the picked points may leave at the others, as a share of the largest displacement.
    pub tolerance: f64,
}

impl Default for Morphing {
    fn default() -> Self {
        Morphing {
            radius: None,
            max_points: 1000,
            tolerance: 1e-3,
        }
    }
}

/// The structural model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "model", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Structure {
    /// A straight elastic beam (Euler–Bernoulli): flags, fins, masts, cantilevers.
    Beam(BeamSpec),
    /// A linear structure given by its natural modes (shapes, frequencies, damping), from a
    /// file an FE program wrote or from a beam.
    Modal(ModalSpec),
    /// A rigid body on springs and dampers (1 to 3 directions): vortex-induced vibration.
    SpringMount(MountSpec),
    /// An external structural solver (FieldCraft, CalculiX with an adapter, ...) speaking
    /// FluidCraft's FSI exchange protocol (docs/models/fsi.md).
    External(ExternalSpec),
    /// A block of elastic material meshed with quadratic hexahedra, with large displacements
    /// and rotations ("Solid Stress" in STAR-CCM+): flaps, flags, membranes-as-solids.
    Solid(crate::fsi_solid::SolidSpec),
}

/// How a beam is held at its ends.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum BeamSupport {
    /// Clamped at the root, free at the tip.
    #[default]
    Cantilever,
    /// Clamped at both ends.
    ClampedClamped,
    /// Pinned (free to turn) at both ends.
    PinnedPinned,
    /// Clamped at the root, pinned at the tip.
    ClampedPinned,
}

/// A straight beam from `root` to `tip`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct BeamSpec {
    /// Root (the clamped end of a cantilever), m.
    pub root: [f64; 3],
    pub tip: [f64; 3],
    /// The direction the beam bends with `second_moment[0]`, e.g. across the flow for a flag;
    /// made perpendicular to the beam.
    pub normal: [f64; 3],
    #[serde(default)]
    pub support: BeamSupport,
    /// Elements along the beam.
    #[serde(default = "default_elements")]
    pub elements: usize,
    /// Young's modulus E, Pa.
    pub youngs_modulus: f64,
    /// Poisson's ratio ν (torsion: G = E / 2(1 + ν)).
    #[serde(default = "default_poisson")]
    pub poisson_ratio: f64,
    /// Density of the material, kg/m³.
    pub density: f64,
    /// Cross-section area, m².
    pub area: f64,
    /// Second moments of area, m⁴: for bending towards `normal` and sideways (w h³/12 for a
    /// strip of width w and thickness h bending through its thickness).
    pub second_moment: [f64; 2],
    /// Torsion constant J, m⁴ (None: the sum of the second moments).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub torsion_constant: Option<f64>,
    /// Structural damping as a share of critical damping in the first two modes (Rayleigh).
    #[serde(default)]
    pub damping_ratio: f64,
}

fn default_elements() -> usize {
    20
}
fn default_poisson() -> f64 {
    0.3
}

/// A structure given by its modes.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ModalSpec {
    /// Mode file (JSON, "fluidcraft-modes" format in docs/models/fsi.md), relative to the case
    /// file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub file: Option<PathBuf>,
    /// Or the modes of this beam.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub beam: Option<BeamSpec>,
    /// Modes kept, lowest first (0: all in the file, 6 of a beam).
    #[serde(default)]
    pub modes: usize,
    /// Damping as a share of critical, for modes the file gives none.
    #[serde(default)]
    pub damping_ratio: f64,
}

/// A rigid body on springs.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct MountSpec {
    /// Mass that moves, kg (the structure alone: the fluid adds its own).
    pub mass: f64,
    /// Directions x, y, z the body may move in.
    #[serde(default = "default_free")]
    pub free: [bool; 3],
    /// Spring stiffness along x, y, z, N/m.
    pub stiffness: [f64; 3],
    /// Damping along x, y, z, N·s/m.
    #[serde(default)]
    pub damping: [f64; 3],
}

fn default_free() -> [bool; 3] {
    [false, true, false]
}

/// An external structural solver.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ExternalSpec {
    pub transport: Transport,
    /// How long to wait for the structural solver to connect or answer, s.
    #[serde(default = "default_timeout")]
    pub timeout: f64,
}

fn default_timeout() -> f64 {
    600.0
}

/// How FluidCraft reaches an external structural solver.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Transport {
    /// FluidCraft listens at `address` ("127.0.0.1:50211") and the solver connects.
    Listen { address: String },
    /// FluidCraft connects to the solver listening at `address`.
    Connect { address: String },
    /// FluidCraft starts `command` with `args` and talks over its standard input and output.
    Process {
        command: String,
        #[serde(default)]
        args: Vec<String>,
    },
}

named!(FsiCoupling);

impl Provenanced for FsiCoupling {
    fn provenance(&self) -> &Provenance {
        &self.provenance
    }
    fn provenance_mut(&mut self) -> &mut Provenance {
        &mut self.provenance
    }
}

fn finite_pos(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

fn len3(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

impl BeamSpec {
    /// Beam length, m.
    pub fn length(&self) -> f64 {
        len3([
            self.tip[0] - self.root[0],
            self.tip[1] - self.root[1],
            self.tip[2] - self.root[2],
        ])
    }

    /// What is wrong with the beam's values, in plain words.
    pub fn problem(&self) -> Option<String> {
        let l = self.length();
        if !finite_pos(l) {
            return Some("the beam's root and tip are at the same place: give its tip".into());
        }
        let axis = [
            (self.tip[0] - self.root[0]) / l,
            (self.tip[1] - self.root[1]) / l,
            (self.tip[2] - self.root[2]) / l,
        ];
        let n = len3(self.normal);
        let along =
            (self.normal[0] * axis[0] + self.normal[1] * axis[1] + self.normal[2] * axis[2]).abs();
        if !finite_pos(n) || along > 0.999 * n {
            return Some("the beam's normal (the direction it bends) must not lie along the beam: give a direction across it".into());
        }
        if self.elements == 0 {
            return Some("the beam needs at least one element (20 is a good start)".into());
        }
        if !finite_pos(self.youngs_modulus)
            || !finite_pos(self.density)
            || !finite_pos(self.area)
            || !self.second_moment.iter().all(|&i| finite_pos(i))
        {
            return Some("Young's modulus, density, cross-section area and both second moments of area must be above zero".into());
        }
        if !(self.poisson_ratio.is_finite()
            && self.poisson_ratio > -1.0
            && self.poisson_ratio < 0.5)
        {
            return Some(
                "Poisson's ratio must lie between −1 and 0.5 (0.3 for steel and aluminium)".into(),
            );
        }
        if self.torsion_constant.is_some_and(|j| !finite_pos(j)) {
            return Some("the torsion constant must be above zero".into());
        }
        if !(self.damping_ratio.is_finite() && (0.0..1.0).contains(&self.damping_ratio)) {
            return Some("the damping ratio is a share of critical damping, from 0 to below 1 (0.01–0.05 for most structures)".into());
        }
        None
    }

    /// Mass per unit length, kg/m.
    pub fn mass_per_length(&self) -> f64 {
        self.density * self.area
    }

    /// Mass of fluid (density `fluid_density`) the beam moves along when it bends towards its
    /// normal, over its own mass: an estimate for a strip of thickness h = √(12 I/A) and width
    /// b = A/h, from the added mass of a flat plate moving square to itself, ρ π c²/4 per
    /// length for a plate c across (Newman, Marine Hydrodynamics, 1977), with c the shorter of
    /// the width and the length. Explicit coupling fails when this is of order one or more
    /// (Causin, Gerbeau & Nobile 2005, Comput. Methods Appl. Mech. Engrg. 194:4506–4527).
    pub fn added_mass_ratio(&self, fluid_density: f64) -> f64 {
        let h = (12.0 * self.second_moment[0] / self.area).sqrt();
        let c = (self.area / h).min(self.length());
        fluid_density * std::f64::consts::PI * c * c / 4.0 / self.mass_per_length()
    }

    /// First natural frequency (Hz) of the beam in bending towards `normal`, from the exact
    /// Euler–Bernoulli solution for its supports (Blevins, Formulas for Natural Frequency and
    /// Mode Shape, 1979, table 8-1: λ₁ = 1.8751 cantilever, 4.7300 clamped–clamped, π pinned–
    /// pinned, 3.9266 clamped–pinned).
    pub fn first_frequency(&self) -> f64 {
        let lambda: f64 = match self.support {
            BeamSupport::Cantilever => 1.875_104_068_711_961,
            BeamSupport::ClampedClamped => 4.730_040_744_862_704,
            BeamSupport::PinnedPinned => std::f64::consts::PI,
            BeamSupport::ClampedPinned => 3.926_602_312_047_919,
        };
        let i = self.second_moment[0].min(self.second_moment[1]);
        let l = self.length();
        lambda * lambda / (2.0 * std::f64::consts::PI * l * l)
            * (self.youngs_modulus * i / self.mass_per_length()).sqrt()
    }
}

impl Structure {
    /// Plain name of the model.
    pub fn label(&self) -> &'static str {
        match self {
            Structure::Beam(_) => "Beam (Euler–Bernoulli)",
            Structure::Modal(_) => "Modal model",
            Structure::SpringMount(_) => "Spring-mounted rigid body",
            Structure::External(_) => "External structural solver",
            Structure::Solid(_) => "Solid (finite elements)",
        }
    }

    /// What is wrong with the model's values, in plain words.
    pub fn problem(&self) -> Option<String> {
        match self {
            Structure::Beam(b) => b.problem(),
            Structure::Modal(m) => match (&m.file, &m.beam) {
                (None, None) => Some(
                    "the modal model needs a mode file or a beam to take the modes from".into(),
                ),
                (Some(_), Some(_)) => {
                    Some("give the modal model a mode file or a beam, not both".into())
                }
                (_, Some(b)) => b.problem(),
                _ if !(m.damping_ratio.is_finite() && (0.0..1.0).contains(&m.damping_ratio)) => {
                    Some(
                        "the damping ratio is a share of critical damping, from 0 to below 1"
                            .into(),
                    )
                }
                _ => None,
            },
            Structure::SpringMount(s) => {
                if !finite_pos(s.mass) {
                    return Some("the mass of the spring-mounted body must be above zero".into());
                }
                if !s.free.iter().any(|&f| f) {
                    return Some("the body must be free to move in at least one direction (free = [x, y, z])".into());
                }
                for i in 0..3 {
                    if s.free[i]
                        && (!finite_pos(s.stiffness[i])
                            || !(s.damping[i].is_finite() && s.damping[i] >= 0.0))
                    {
                        return Some(format!("direction {} moves, so it needs a spring stiffness above zero and a damping of zero or more", ["x", "y", "z"][i]));
                    }
                }
                None
            }
            Structure::Solid(sd) => sd.problem(),
            Structure::External(e) => {
                let empty = match &e.transport {
                    Transport::Listen { address } | Transport::Connect { address } => {
                        address.trim().is_empty()
                    }
                    Transport::Process { command, .. } => command.trim().is_empty(),
                };
                if empty {
                    Some("give the external solver's address (host:port) or the command that starts it".into())
                } else if !finite_pos(e.timeout) {
                    Some("the timeout must be above zero (seconds)".into())
                } else {
                    None
                }
            }
        }
    }

    /// Lowest natural frequency, Hz, when it follows from the case alone.
    pub fn first_frequency(&self) -> Option<f64> {
        match self {
            Structure::Beam(b) => (b.problem().is_none()).then(|| b.first_frequency()),
            Structure::Modal(ModalSpec { beam: Some(b), .. }) => {
                (b.problem().is_none()).then(|| b.first_frequency())
            }
            Structure::SpringMount(s) => (0..3)
                .filter(|&i| s.free[i] && finite_pos(s.stiffness[i]))
                .map(|i| (s.stiffness[i] / s.mass).sqrt() / (2.0 * std::f64::consts::PI))
                .reduce(f64::min),
            Structure::Solid(sd) => (sd.problem().is_none()).then(|| sd.estimate_first_frequency()).flatten(),
            _ => None,
        }
    }

    /// [`BeamSpec::added_mass_ratio`] of a beam (or of the beam a modal model is taken from).
    pub fn added_mass_ratio(&self, fluid_density: f64) -> Option<f64> {
        match self {
            Structure::Beam(b) | Structure::Modal(ModalSpec { beam: Some(b), .. }) => b
                .problem()
                .is_none()
                .then(|| b.added_mass_ratio(fluid_density)),
            Structure::Solid(sd) => sd.problem().is_none().then(|| sd.added_mass_ratio(fluid_density)).flatten(),
            _ => None,
        }
    }

    /// Density of the structure's material, kg/m³, when the model has one (beams).
    pub fn density(&self) -> Option<f64> {
        match self {
            Structure::Beam(b) | Structure::Modal(ModalSpec { beam: Some(b), .. }) => {
                Some(b.density)
            }
            Structure::Solid(sd) => Some(sd.density),
            _ => None,
        }
    }
}

impl FsiCoupling {
    /// A coupling of `surfaces` to `structure` with the default (implicit, IQN-ILS) settings.
    pub fn new(name: &str, surfaces: Vec<String>, structure: Structure) -> FsiCoupling {
        FsiCoupling {
            name: name.into(),
            surfaces,
            structure,
            coupling: CouplingScheme::default(),
            acceleration: Acceleration::default(),
            relaxation: default_relaxation(),
            tolerance: default_tolerance(),
            max_iterations: default_max_iterations(),
            flow_iterations: default_flow_iterations(),
            reuse_steps: 0,
            mapping: Mapping::default(),
            morphing: Morphing::default(),
            monitor_point: None,
            provenance: Provenance::User,
        }
    }

    /// Outer iterations a time step takes: one per coupling iteration.
    pub fn outer_iterations(&self) -> usize {
        match self.coupling {
            CouplingScheme::Explicit => 1,
            CouplingScheme::Implicit => self.max_iterations.max(1),
        }
    }

    /// What is wrong with the coupling settings themselves, in plain words.
    pub fn settings_problem(&self) -> Option<String> {
        if !(self.relaxation.is_finite() && self.relaxation > 0.0 && self.relaxation <= 1.0) {
            return Some(
                "the relaxation factor must lie above 0 and at most 1 (0.5 is a safe start)".into(),
            );
        }
        if !finite_pos(self.tolerance) || self.tolerance >= 1.0 {
            return Some("the coupling tolerance is a share of the displacement, above 0 and below 1 (1e-4 is usual)".into());
        }
        if self.max_iterations == 0 || self.flow_iterations == 0 {
            return Some("the coupling and flow iterations must be at least 1".into());
        }
        if self.morphing.radius.is_some_and(|r| !finite_pos(r)) {
            return Some("the morphing radius must be above zero (or automatic)".into());
        }
        if self.morphing.max_points < 4 || !finite_pos(self.morphing.tolerance) {
            return Some(
                "morphing needs at least 4 control points and a tolerance above zero".into(),
            );
        }
        None
    }
}

/// The set-up checks of the case's FSI couplings, at `fsi/<name>`.
pub fn issues(s: &Setup) -> Vec<Issue> {
    let mut v = vec![];
    let surfaces = s.named_surfaces();
    for (k, c) in s.fsi.iter().enumerate() {
        let node = NodePath::new(&["fsi", &c.name]);
        if k > 0 {
            v.push(Issue::error(node.clone(), format!("FSI \"{}\": one FSI coupling per case for now; put all of the structure's surfaces in \"{}\"", c.name, s.fsi.0[0].name)).rule("fsi.one_only"));
        }
        if c.surfaces.is_empty() {
            v.push(
                Issue::error(
                    node.clone(),
                    format!(
                        "FSI \"{}\" names no surface: pick the wall surfaces the structure carries",
                        c.name
                    ),
                )
                .rule("fsi.no_surface"),
            );
        }
        for sf in &c.surfaces {
            if !surfaces.contains(sf) {
                v.push(
                    Issue::error(
                        node.clone(),
                        format!(
                            "FSI \"{}\" names surface \"{sf}\", which no part has",
                            c.name
                        ),
                    )
                    .rule("fsi.surface_unknown"),
                );
                continue;
            }
            for r in s.regions.iter() {
                if let Some(b) = r
                    .boundaries
                    .iter()
                    .find(|b| b.surfaces.contains(sf) || b.name == *sf)
                {
                    let why = match b.kind {
                        BoundaryKind::Wall { slip: false } => None,
                        BoundaryKind::Wall { slip: true } => Some("a slip wall: the structure's surface takes the fluid along with it, so make it a no-slip wall"),
                        _ => Some("not a wall: a structure moves walls"),
                    };
                    if let Some(why) = why {
                        v.push(Issue::error(node.clone(), format!("surface \"{sf}\" of FSI \"{}\" is boundary \"{}\", which is {why}", c.name, b.name)).rule("fsi.surface_not_wall"));
                    }
                }
            }
            if let Some(b) = s.bodies.iter().find(|b| b.surfaces.contains(sf)) {
                v.push(
                    Issue::error(node.clone(), format!("surface \"{sf}\" belongs to rigid body \"{}\" and to FSI \"{}\": a surface moves with one of them", b.name, c.name))
                        .rule("fsi.surface_on_body"),
                );
            }
        }
        if let Structure::Solid(sd) = &c.structure {
            v.extend(crate::fsi_solid::issues(c, sd));
        }
        if let Some(p) = c.structure.problem() {
            v.push(
                Issue::error(node.clone(), format!("FSI \"{}\": {p}", c.name))
                    .rule("fsi.structure"),
            );
        }
        if let Some(p) = c.settings_problem() {
            v.push(
                Issue::error(node.clone(), format!("FSI \"{}\": {p}", c.name)).rule("fsi.settings"),
            );
        }
        if s.moving_bodies() {
            let mut i = Issue::error(node.clone(), "FSI and a body that moves freely in the same case are not supported yet: fix the body, or remove the FSI coupling")
                .rule("fsi.with_free_body");
            if let Some(b) = s.bodies.iter().find(|b| matches!(b.motion, BodyMotion::Free { .. })) {
                i = i.fix(format!("Hold {} still", b.name), "body.set", json!({"body": Body { motion: BodyMotion::Fixed, ..b.clone() }}));
            }
            v.push(i);
        }
        for r in s.regions.iter() {
            if let Some(p) = s.physics.by_name(&r.physics) {
                if matches!(p.phases, Phases::FreeSurface { .. }) {
                    v.push(
                        Issue::error(
                            node.clone(),
                            "FSI runs with single-phase flow for now, not with a free surface",
                        )
                        .rule("fsi.free_surface")
                        .fix("Remove the FSI coupling", "setup.delete", json!({"kind": "fsi", "name": c.name})),
                    );
                }
                if !p.equation_of_state.is_constant_density() {
                    v.push(
                        Issue::error(node.clone(), "FSI runs on the pressure-based solver (constant density) for now, not with a compressible gas")
                            .rule("fsi.compressible")
                            .fix("Set the density constant", "physics.set", json!({"name": p.name, "equation_of_state": {"type": "constant_density"}})),
                    );
                }
            }
            // both turn or bend the same mesh every time step
            if let Some((z, _)) = crate::rotation::sliding_zones(r).first() {
                v.push(
                    Issue::error(node.clone(), format!("zone \"{}\" of region \"{}\" is a sliding mesh, and FSI does not work with a sliding mesh yet", z.name, r.name))
                        .rule("fsi.sliding_mesh")
                        .hint("set the zone's rotor motion to frozen rotor, or remove the FSI coupling"),
                );
            }
        }
        // the run takes the first region's physics (the solvers run the first region only), and stops at the Eulerian model
        if let Some(p) = s.regions.get(0).and_then(|r| s.physics.by_name(&r.physics)).filter(|p| k == 0 && p.eulerian.is_some()) {
            v.push(
                Issue::error(node.clone(), format!("FSI runs with single-phase flow for now, not with the Eulerian multiphase model (physics \"{}\" has it on): the run stops", p.name))
                    .rule("fsi.eulerian")
                    .fix("Switch the Eulerian model off", "eulerian.set", json!({"physics": p.name, "eulerian": null}))
                    .hint("Or remove the FSI coupling (setup.delete)."),
            );
        }
        if c.coupling == CouplingScheme::Explicit && c.acceleration != Acceleration::default() {
            v.push(
                Issue::info(node.clone(), format!("FSI \"{}\" exchanges once per step (explicit), so its acceleration setting is not used", c.name))
                    .rule("fsi.acceleration_unused")
                    .fix("Iterate every step (implicit)", "fsi.set", json!({"fsi": FsiCoupling { coupling: CouplingScheme::Implicit, ..c.clone() }})),
            );
        }
    }
    v
}

/// Rename a surface in the FSI couplings that name it (a part was renamed); whether any did.
pub fn rename_surfaces(s: &mut Setup, old_prefix: &str, new_prefix: &str) -> bool {
    let mut any = false;
    for c in s.fsi.0.iter_mut() {
        let mut hit = false;
        for x in c.surfaces.iter_mut().filter(|x| x.starts_with(old_prefix)) {
            *x = format!("{new_prefix}{}", &x[old_prefix.len()..]);
            hit = true;
        }
        if hit {
            c.provenance.touch();
            any = true;
        }
    }
    any
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flag() -> BeamSpec {
        BeamSpec {
            root: [0.0; 3],
            tip: [0.35, 0.0, 0.0],
            normal: [0.0, 1.0, 0.0],
            support: BeamSupport::Cantilever,
            elements: 20,
            youngs_modulus: 1.4e6,
            poisson_ratio: 0.4,
            density: 1000.0,
            area: 0.02,
            second_moment: [0.02f64.powi(3) / 12.0, 0.02 / 12.0],
            torsion_constant: None,
            damping_ratio: 0.0,
        }
    }

    #[test]
    fn old_case_files_and_defaults() {
        // a setup without an fsi list reads, and a minimal coupling gets its defaults
        let s: Setup = serde_json::from_value(json!({})).unwrap();
        assert!(s.fsi.is_empty());
        let c: FsiCoupling = serde_json::from_value(json!({
            "name": "Flag", "surfaces": ["Flag/surface"],
            "structure": {"model": "spring_mount", "mass": 2.0, "stiffness": [0.0, 100.0, 0.0]}
        }))
        .unwrap();
        assert_eq!(c.coupling, CouplingScheme::Implicit);
        assert_eq!(c.acceleration, Acceleration::IqnIls);
        assert_eq!(c.max_iterations, 20);
        assert_eq!(c.morphing, Morphing::default());
        let Structure::SpringMount(m) = &c.structure else {
            panic!()
        };
        assert_eq!(m.free, [false, true, false]);
        assert!(c.structure.problem().is_none());
        let f = c.structure.first_frequency().unwrap();
        assert!((f - (50.0f64).sqrt() / (2.0 * std::f64::consts::PI)).abs() < 1e-12);
    }

    #[test]
    fn beam_checks_and_frequency() {
        let b = flag();
        assert!(b.problem().is_none());
        // f1 = 1.8751² / (2π L²) · sqrt(E I / (ρ A))
        let ei = 1.4e6 * 0.02f64.powi(3) / 12.0;
        let f = 1.875_104_068_711_961f64.powi(2) / (2.0 * std::f64::consts::PI * 0.35 * 0.35)
            * (ei / 20.0).sqrt();
        assert!((b.first_frequency() - f).abs() < 1e-12);
        let along = BeamSpec {
            normal: [1.0, 0.0, 0.0],
            ..flag()
        };
        assert!(along.problem().unwrap().contains("normal"));
        let soft = BeamSpec {
            youngs_modulus: 0.0,
            ..flag()
        };
        assert!(soft.problem().is_some());
        // a strip 2 cm thick and 1 m wide (A = 0.02, I = 1·0.02³/12), 0.35 m long, as dense as
        // water, in water: ρ π L²/4 / (ρ A) = π 0.35² / (4 · 0.02) = 4.8
        let r = b.added_mass_ratio(1000.0);
        assert!(
            (r - std::f64::consts::PI * 0.35 * 0.35 / 0.08).abs() < 1e-9,
            "{r}"
        );
    }
}
