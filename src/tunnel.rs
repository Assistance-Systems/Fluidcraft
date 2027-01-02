//! Virtual wind tunnel for an arbitrary STL part. Flow is along +x.
//!
//! [`TunnelCase`] sets the tunnel up and advances it in chunks, so a command-line run
//! ([`run`]) and the desktop app drive the same code. [`TunnelOpts`] is also the on-disk case
//! file (TOML, `*.fluidcraft.toml`).

use crate::geometry::{Grid, Shape, TriMesh, V3};
use crate::lattice::{D3Q19, D3Q27};
use crate::mean_wind::{MeanWind, WindMean};
use crate::meshview::LatticeMesh;
use crate::output;
use crate::refine::{self, Refined, Region};
use crate::sim::Sim;
use crate::solver::{Collision, Face, Obstacle, OverTime, Setup, Solver};
use crate::stl;
use fluidcraft_case::scene::Component;
use fluidcraft_case::setup::{ScaleResolving, WallTreatment};
use fluidcraft_case::wind::WindProfile;
use fluidcraft_mesh::memory::{self, Fit, Left};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::fs;
use std::io;
use crate::case::Precision;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct TunnelOpts {
    pub stl: PathBuf,
    /// Multiply STL coordinates by this to get metres (0.001 for millimetre files).
    pub scale: f64,
    /// Free-stream speed, m/s.
    pub speed: f64,
    /// Kinematic viscosity, m²/s (air ≈ 1.5e-5, water ≈ 1.0e-6). In a full case the fluid is
    /// the setup's material ([`crate::case::Case::tunnel_opts`] takes it from there); a file
    /// without it has the 1.5e-5 m²/s FluidCraft used before.
    #[serde(default = "legacy_nu")]
    pub nu: f64,
    /// Fluid density, kg/m³ (1.2 in a file without it, as before).
    #[serde(default = "legacy_rho")]
    pub rho: f64,
    /// Grid cells across the part's largest frontal dimension.
    pub cells: usize,
    /// Number of times the flow passes through the tunnel.
    pub flow_throughs: f64,
    pub out: PathBuf,
    /// Collision model: `trt` (D3Q19) or `cumulant` (D3Q27).
    pub collision: Collision,
    /// How the flow field is initialised before the run.
    pub init: InitOpts,
    /// The solid parts (`[[tunnel.parts]]`): parametric SolidCraft designs, triangle or STEP
    /// files, or simple shapes, in metres. When there are any, `stl` and `scale` are not used for the
    /// geometry.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub parts: Vec<crate::parts::Part>,
    /// Local grid refinement around the part and its wake (`[tunnel.refinement]`).
    #[serde(skip_serializing_if = "RefineOpts::is_off")]
    pub refinement: RefineOpts,
    /// Single (f32) or double (f64) precision populations. A full case takes this from the
    /// solver's precision.
    #[serde(skip_serializing_if = "is_single")]
    pub precision: Precision,
    /// The six outer faces as the setup's boundaries make them (a full case's
    /// [`crate::case::Case::tunnel_opts`] fills it in); `None`: velocity inlet at −X, pressure
    /// outlet at +X and the free stream on the four sides ([`TUNNEL_FACES`]).
    #[serde(skip)]
    pub faces: Option<TunnelFaces>,
    /// The fluid as a material: the setup's, which `nu` and `rho` come from (a full case's
    /// [`crate::case::Case::tunnel_opts`] fills it in); `None`: the fluid `nu` and `rho` make.
    #[serde(skip)]
    pub fluid: Option<fluidcraft_case::setup::Material>,
    /// The tunnel's size as the region's domain gives it (a full case's
    /// [`crate::case::Case::tunnel_opts`] fills it in when you set the domain); `None`, or an
    /// automatic domain: the lattice's own tunnel ([`extents`]).
    #[serde(skip)]
    pub domain: Option<fluidcraft_case::setup::Domain>,
    /// The physics zones in the flow (trees, porous media, fans, propeller disks): the wind tunnel
    /// region's (a full case's [`crate::case::Case::tunnel_opts`] fills them in). What the lattice
    /// takes of them is in [`crate::zones`].
    #[serde(skip)]
    pub zones: Vec<fluidcraft_case::zones::PhysicsZone>,
    /// The direction plants grow in ([`fluidcraft_case::vegetation::up`]), filled in with `zones`.
    #[serde(skip, default = "upwards")]
    pub up: [f64; 3],
    /// The walls that move: sides of the tunnel and surfaces of the parts (a full case's
    /// [`crate::case::Case::tunnel_opts`] fills them in for a lattice run).
    #[serde(skip)]
    pub moving: Vec<crate::moving::MovingWall>,
    /// The walls that are rough, as `moving`. They are where they take the friction of the law of the wall.
    #[serde(skip)]
    pub rough: Vec<crate::moving::RoughWall>,
    /// Whether the walls take their friction from the law of the wall ([`takes_law`]): the physics' wall treatment (a full
    /// case's [`crate::case::Case::tunnel_opts`] fills it in).
    #[serde(skip)]
    pub wall_treatment: WallTreatment,
    /// What the fluid carries, heat, gases and smoke, and the mouths that it comes out of or goes into (a full case's
    /// [`crate::case::Case::tunnel_opts`] fills it in for a lattice run).
    #[serde(skip)]
    pub carries: crate::carried::Carries,
    /// From when on the run keeps the mean of the flow in every cell, and how it swings about it (a full case's
    /// [`crate::case::Case::tunnel_opts`] fills it in for a lattice run). `None`: it keeps none.
    #[serde(skip)]
    pub means: Option<MeansFrom>,
}

/// From when on a run takes the mean of the flow.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum MeansFrom {
    /// The run decides: when the wind has gone through the tunnel twice, in still air when what rises could have gone its length ten times,
    /// and half-way at the latest ([`TunnelCase::run_until`]).
    #[default]
    Settled,
    /// This time, s.
    Time(f64),
}

fn upwards() -> [f64; 3] {
    fluidcraft_case::vegetation::up(None)
}

fn is_single(p: &Precision) -> bool {
    *p == Precision::Single
}

/// The kinematic viscosity of a tunnel file that names none: air as FluidCraft took it before
/// the fluid came from the material library.
fn legacy_nu() -> f64 {
    1.5e-5
}

/// The density of a tunnel file that names none (see [`legacy_nu`]).
fn legacy_rho() -> f64 {
    1.2
}

/// How many nested grid levels the tunnel uses.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum RefineMode {
    /// One uniform grid with the part's spacing everywhere.
    #[default]
    Off,
    /// Levels chosen from the cells across the part: about 8 cells across it on the coarsest
    /// level, at most 3 levels of refinement.
    Auto,
    /// Exactly [`RefineOpts::levels`] levels of refinement.
    Fixed,
}

/// Local grid refinement (`[tunnel.refinement]`): the far field on a coarse grid, nested boxes
/// with half the spacing (and half the time step) of their parent around the part and its
/// wake. `cells` stays the number of cells across the part on the finest level.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct RefineOpts {
    pub mode: RefineMode,
    /// Levels of refinement with [`RefineMode::Fixed`] (each halves the spacing), 1 to 4.
    pub levels: usize,
    /// Room between the part and the finest box's sides, in part lengths, and at least eight of its cells where that is
    /// less than half a length; each coarser box has twice as much.
    pub margin: f64,
    /// Length of the finest box behind the part, in part lengths; each coarser box reaches
    /// twice as far, up to the tunnel's sponge zone. With `dynamic` it is where the boxes start.
    pub wake: f64,
    /// Let the boxes follow the flow while it runs: each level's box is moved and resized to
    /// cover the cells where `criterion` exceeds `threshold` (solution-driven refinement).
    pub dynamic: bool,
    /// What the dynamic boxes follow.
    pub criterion: crate::refine::Criterion,
    /// Refine where the criterion (|ω| Δx / U or |∇u| Δx / U) exceeds this. Lower values
    /// refine more of the flow.
    pub threshold: f64,
    /// Flow-throughs between checks of the criterion.
    pub interval: f64,
    /// Most cells all levels together may hold, in millions (0: no limit). When the flow
    /// asks for more, the threshold is raised until the boxes fit.
    pub max_cells_m: f64,
}

impl Default for RefineOpts {
    fn default() -> Self {
        RefineOpts {
            mode: RefineMode::Off,
            levels: 2,
            margin: 0.5,
            wake: 1.5,
            dynamic: false,
            criterion: crate::refine::Criterion::Vorticity,
            threshold: DEFAULT_THRESHOLD,
            interval: 0.05,
            max_cells_m: 0.0,
        }
    }
}

/// Default threshold of the dynamic refinement criterion.
pub const DEFAULT_THRESHOLD: f64 = 0.05;

impl RefineOpts {
    pub fn is_off(&self) -> bool {
        self.mode == RefineMode::Off
    }

    /// Levels of refinement for a grid with `cells` across the part on the finest level. The
    /// coarsest level keeps at least 4 cells across the part.
    pub fn levels_for(&self, cells: usize) -> usize {
        let fit = (cells.max(4) / 4).ilog2() as usize;
        match self.mode {
            RefineMode::Off => 0,
            RefineMode::Auto => ((cells.max(8) / 8).ilog2() as usize).min(3),
            RefineMode::Fixed => self.levels.min(4),
        }
        .min(fit)
    }

    /// How far the finest box reaches round the part, and how much further behind it, in part lengths.
    fn reach(&self) -> [f64; 2] {
        [self.margin.max(0.0), self.wake.max(0.0)]
    }
}

/// How the flow field starts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum InitMode {
    /// Fluid at rest; the inlet speed ramps up smoothly (the behaviour before version 0.3).
    Rest,
    /// Uniform free-stream velocity everywhere, no ramp.
    #[default]
    Freestream,
    /// Run a simplified model first (laminar, capped Reynolds number, optionally on a coarser
    /// grid), then start the full model from its velocity and pressure field.
    Precursor,
}

/// Initial-condition settings (`[tunnel.init]` in the case file).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct InitOpts {
    pub mode: InitMode,
    /// The simplified run used by [`InitMode::Precursor`].
    pub precursor: PrecursorOpts,
    /// How uneven the flow is when the run starts: a weak swirl across the wind, round the part, with this share of the
    /// wind's speed (0.02: 2 %; 0: none; 0.2 at most). It leaves with the wind in the first flow-through. A part that is the
    /// same on both sides, such as a ball, a mast or a box, lies evenly on the lattice, and without anything uneven its wake
    /// takes more than thirty of its lengths before it swings and sheds vortices. New cases have 2 %; a case file that
    /// says nothing has none, and neither has air that no wind blows through.
    pub disturbance: f64,
}

/// The [`InitOpts::disturbance`] of a new case.
pub const START_DISTURBANCE: f64 = 0.02;
/// The largest [`InitOpts::disturbance`]: more is a wind from another side.
pub const MOST_DISTURBANCE: f64 = 0.2;

impl Default for InitOpts {
    fn default() -> Self {
        InitOpts { mode: InitMode::Freestream, precursor: PrecursorOpts::default(), disturbance: 0.0 }
    }
}

/// The simplified model that initialises the full run (`[tunnel.init.precursor]`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct PrecursorOpts {
    /// Collision model of the simplified run; TRT on D3Q19 is the cheapest.
    pub collision: Collision,
    /// Grid coarsening: 1 = same grid as the full run, 2 = half the cells across the part
    /// (8× fewer cells and 2× fewer steps), 4 = a quarter.
    pub coarsen: usize,
    /// Upper limit on the Reynolds number of the simplified run. The viscosity is raised to
    /// reach it, and further if needed to keep the laminar run stable (τ ≥ 0.51).
    pub max_reynolds: f64,
    /// Length of the simplified run, in flow-throughs.
    pub flow_throughs: f64,
}

impl Default for PrecursorOpts {
    fn default() -> Self {
        PrecursorOpts { collision: Collision::Trt, coarsen: 2, max_reynolds: 500.0, flow_throughs: 1.0 }
    }
}

/// Lowest relaxation time the laminar precursor runs at.
const PRECURSOR_MIN_TAU: f64 = 0.51;
/// Lattice inlet speed of every tunnel.
pub const U_LAT: f64 = 0.05;
/// The Reynolds number of a part, by its largest size across the wind, from which its walls take the friction of the law of
/// the wall unless you say something else. That is the law of a layer that is turbulent all the way. On a smooth part at a
/// lower Reynolds number much of the layer is laminar: it has less friction, and it leaves a round part sooner (a sphere has
/// a drag coefficient of 0.4 to 0.5 up to 3e5, and near 0.1 beyond 4e5).
pub const TURBULENT: f64 = 5e5;

/// Whether a run whose finest cells have the relaxation time `tau` takes a turbulence model: they are too large for the
/// smallest eddies of its flow.
pub fn takes_les(tau: f64) -> bool {
    tau < 0.51
}

/// Whether the turbulence model of such a run counts the strain by what it has over its mean in time, and not all of it
/// ([`crate::solver::eddies`]). So it does where a plume rises over a fire or in still air. The hot gas slides past the air at its edge,
/// and there are no eddies in that at first. Smagorinsky's model takes it for eddies all the same and makes the edge tough: over a gas
/// burner the plume went up as a smooth column, drew in too little air, and was half as warm again as it should be
/// (`lbm-fire-mccaffrey-plume`).
pub fn eddies_over_the_mean(o: &TunnelOpts) -> bool {
    o.carries.plume(o.faces.as_ref())
}

/// What the turbulence model of such a run is called.
pub fn les_name(o: &TunnelOpts) -> &'static str {
    if eddies_over_the_mean(o) {
        "Smagorinsky LES (shear-improved)"
    } else {
        "Smagorinsky LES"
    }
}

/// How fast the flow must swing for that to be an eddy, over U/L with the fastest speed in the run and the size of the part.
const EDDIES_SWING: f64 = 0.25;

/// Whether the walls of such a run at the Reynolds number `re` take the friction of the law of the wall, with the wall
/// treatment `t` of its physics. (Where its cells are small enough to see the layer beside a wall, that wall holds the fluid
/// all the same.)
pub fn takes_law(t: WallTreatment, tau: f64, re: f64) -> bool {
    takes_les(tau)
        && match t {
            WallTreatment::AllYPlus => re >= TURBULENT,
            WallTreatment::LowYPlus => false,
            WallTreatment::WallFunctions => true,
        }
}

impl Default for TunnelOpts {
    fn default() -> Self {
        TunnelOpts {
            stl: PathBuf::new(),
            scale: 1.0,
            speed: 10.0,
            // the library's air (15 °C, sea level), the material a new case's fluid is
            nu: AIR_NU,
            rho: AIR_RHO,
            cells: 32,
            flow_throughs: 3.0,
            out: PathBuf::from("out"),
            collision: Collision::Trt,
            init: InitOpts::default(),
            parts: Vec::new(),
            refinement: RefineOpts::default(),
            precision: Precision::Single,
            faces: None,
            fluid: None,
            domain: None,
            zones: Vec::new(),
            up: upwards(),
            moving: Vec::new(),
            rough: Vec::new(),
            wall_treatment: WallTreatment::default(),
            carries: Default::default(),
            means: None,
        }
    }
}

/// Density of the library's air, kg/m³ ([`fluidcraft_case::setup::materials`]).
pub const AIR_RHO: f64 = 1.225;
/// Kinematic viscosity of the library's air, m²/s: 1.789e-5 Pa·s over 1.225 kg/m³.
pub const AIR_NU: f64 = 1.789e-5 / 1.225;

/// Case file format version written by [`TunnelOpts::save`].
/// A full case (meshes, solver, stopping criteria, reports…) is [`crate::case::Case`], which
/// writes version 2.
pub const CASE_VERSION: u32 = 1;

#[derive(Serialize, Deserialize)]
struct CaseFile {
    #[serde(alias = "flowcraft_case")] // rename-keep: case files written before the rename
    fluidcraft_case: u32,
    tunnel: TunnelOpts,
}

impl TunnelOpts {
    /// The speed at the top of the colour scale of the quick pictures of the flow, m/s: 1.6 times that of the wind, or that of the fastest
    /// plume or jet where that is more, as in still air.
    pub fn picture_top(&self) -> f64 {
        (1.6 * self.speed).max(self.carries.peak)
    }

    /// Read a case file. Relative paths in it are taken relative to the file.
    pub fn load(path: &Path) -> io::Result<TunnelOpts> {
        let text = fs::read_to_string(path)?;
        let mut o = TunnelOpts::from_toml(&text)?;
        let base = path.parent().unwrap_or(Path::new("."));
        for p in [&mut o.stl, &mut o.out] {
            crate::case::from_folder(base, p);
        }
        crate::parts::resolve_paths(&mut o.parts, base);
        Ok(o)
    }

    /// Settings of the simplified run that initialises this case, when it uses one: the same
    /// tunnel on the coarser grid with the precursor's collision model. Its Reynolds number is
    /// capped when the case is built ([`TunnelCase::precursor`]).
    pub fn precursor(&self) -> Option<TunnelOpts> {
        if self.init.mode != InitMode::Precursor {
            return None;
        }
        let p = &self.init.precursor;
        Some(TunnelOpts {
            cells: (self.cells / p.coarsen.max(1)).max(4),
            flow_throughs: p.flow_throughs.max(0.05),
            collision: p.collision,
            init: InitOpts { mode: InitMode::Freestream, ..self.init.clone() },
            ..self.clone()
        })
    }

    /// Reynolds-number cap of the precursor: [`PrecursorOpts::max_reynolds`], lowered further
    /// when its grid needs more viscosity for a stable laminar run.
    pub fn precursor_re_cap(&self, u_lat: f64) -> f64 {
        let cells = (self.cells / self.init.precursor.coarsen.max(1)).max(4);
        let re_stable = u_lat * cells as f64 / ((PRECURSOR_MIN_TAU - 0.5) / 3.0);
        self.init.precursor.max_reynolds.max(1.0).min(re_stable)
    }

    /// The `[tunnel]` table of a case file of any version this FluidCraft reads.
    pub fn from_toml(text: &str) -> io::Result<TunnelOpts> {
        let cf: CaseFile = toml::from_str(text).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.to_string()))?;
        if cf.fluidcraft_case > crate::case::CASE_VERSION {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("case file version {} is newer than this FluidCraft. Update FluidCraft (Help > About shows your version): https://github.com/Assistance-Systems/Fluidcraft/releases/latest", cf.fluidcraft_case)));
        }
        Ok(cf.tunnel)
    }

    pub fn save(&self, path: &Path) -> io::Result<()> {
        let cf = CaseFile { fluidcraft_case: CASE_VERSION, tunnel: self.clone() };
        fs::write(path, toml::to_string_pretty(&cf).map_err(io::Error::other)?)
    }
}

/// The tunnel's free length on each side of a part of `size` (m), m: `[[−X, +X], [−Y, +Y],
/// [−Z, +Z]]`. The region's `domain` when you set one; else the lattice's own tunnel: 2 frontal
/// sizes towards −X, 5 towards +X and 1.5 towards ±Y and ±Z, a frontal size being the larger of
/// the part's sizes along Y and Z. An automatic `domain` with its floor at the part's lowest
/// point ([`fluidcraft_case::setup::Domain::automatic_on_ground`]) keeps the lattice's own
/// tunnel but for the floor: 0 towards −Z.
pub fn extents(size: [f64; 3], domain: Option<&fluidcraft_case::setup::Domain>) -> [[f64; 2]; 3] {
    match domain.filter(|d| !d.automatic) {
        Some(d) => d.metres(size),
        None => {
            let l = size[1].max(size[2]);
            let floor = if domain.is_some_and(|d| d.z_min == 0.0) { 0.0 } else { 1.5 * l };
            [[2.0 * l, 5.0 * l], [1.5 * l; 2], [floor, 1.5 * l]]
        }
    }
}

/// Tunnel size around a part of `size` (m) with `cells` across its largest frontal dimension,
/// in the free lengths of [`extents`] and between the sides `faces` ([`tunnel_lattice`]). Returns
/// grid dimensions and spacing.
pub fn layout(size: [f64; 3], cells: usize, domain: Option<&fluidcraft_case::setup::Domain>, faces: Option<&TunnelFaces>) -> ([usize; 3], f64) {
    let g = tunnel_lattice([0.0; 3], size, cells, domain, faces);
    (g.dims(), g.dx)
}

/// The tunnel's lattice around a part of `size` (m) with its lowest corner at `lo`, `cells` of its
/// cells across the part's largest frontal dimension.
///
/// The sides of the tunnel lie where the domain has them, however large the cells are: the plane in
/// which a wall holds the flow, a mirror turns it and an open side sets it. All but a mirror have a
/// layer of cells of their own outside that plane. The cells rarely fill the room between two sides
/// exactly, and then a side lies up to half a cell off: the one further from the part, or both of
/// them where the part is as far from each. The ground lies where it should. A part that goes from
/// side to side keeps doing so: the room is as wide as it, or less.
///
/// A part in the middle that is a whole number of cells wide, as its largest frontal dimension is, has
/// as many whole cells on each side: its faces lie midway between two rows of centres. If they lay right
/// on a row, that row would be in the part on one side and not on the other, and the flow round a part
/// that is alike on both sides would lean to one.
fn tunnel_lattice(lo: [f64; 3], size: [f64; 3], cells: usize, domain: Option<&fluidcraft_case::setup::Domain>, faces: Option<&TunnelFaces>) -> Grid {
    // far more cells than any computer holds, and few enough to count with
    const MOST: f64 = 1e12;
    let dx = size[1].max(size[2]) / cells as f64;
    let (e, kinds) = (extents(size, domain), faces.map_or(TUNNEL_FACES, |f| f.kinds));
    let (mut dims, mut origin) = ([0; 3], [0.0; 3]);
    for a in 0..3 {
        let (wide, room) = (size[a] / dx, (size[a] + e[a][0] + e[a][1]) / dx);
        let ground = a == 2 && matches!(kinds[a][0], Face::Wall | Face::Symmetry);
        let beside = (e[a][0] / dx).round();
        let in_the_middle = !ground && e[a][0] == e[a][1] && beside >= 1.0 && (wide - wide.round()).abs() < 1e-6;
        let across = if e[a] == [0.0; 2] {
            (room + 1e-6).floor()
        } else if in_the_middle {
            wide.round() + 2.0 * beside
        } else {
            room.round()
        };
        let across = across.clamp(1.0, MOST);
        let more = (across - room) * dx;
        let before = match e[a] {
            [near, far] if ground || near < far => 0.0,
            [far, near] if near < far => more,
            _ => 0.5 * more,
        };
        let own = kinds[a].map(|side| usize::from(!matches!(side, Face::Symmetry | Face::Periodic)));
        dims[a] = across as usize + own[0] + own[1];
        origin[a] = lo[a] - e[a][0] - before + (0.5 - own[0] as f64) * dx;
    }
    Grid::new(dims, origin, dx)
}

/// Approximate memory use of the solver per grid cell, bytes (two population arrays, 4 bytes
/// a value in single precision and 8 in double, plus flags and boundary data).
pub fn bytes_per_cell(c: Collision, p: Precision) -> usize {
    let q = match c {
        Collision::Trt => 19,
        Collision::Cumulant => 27,
    };
    let w = match p {
        Precision::Single => 4,
        Precision::Double => 8,
    };
    2 * q * w + 8
}

/// Boundary conditions of the tunnel: velocity inlet at −x, pressure outlet at +x, free-stream
/// velocity on the four sides.
pub const TUNNEL_FACES: [[Face; 2]; 3] = [[Face::Velocity, Face::Pressure], [Face::Velocity, Face::Velocity], [Face::Velocity, Face::Velocity]];

/// What of the faces decides how the lattice looks ([`TunnelFaces::mesh_shape`]): the kinds, and the
/// kinds as damped.
pub type MeshShape = ([[Face; 2]; 3], [[Face; 2]; 3]);

/// The tunnel's six outer faces as the lattice solver takes them, made from the boundaries of a
/// case's setup: what each face is and, on a velocity face, the velocity it holds.
#[derive(Clone, Debug, PartialEq)]
pub struct TunnelFaces {
    /// `kinds[axis][0 = the −side, 1 = the +side]`
    pub kinds: [[Face; 2]; 3],
    /// The velocity a velocity face holds, m/s (others: unused).
    pub velocity: [[[f64; 3]; 2]; 3],
    /// The flow the run starts from and that the part meets: the main inlet's velocity, m/s.
    pub free_stream: [f64; 3],
    /// An atmospheric wind profile on a velocity face: `velocity` is then the wind at the
    /// profile's reference height, and the speed follows the log law up from the ground.
    pub wind: [[Option<WindProfile>; 2]; 3],
    /// The main inlet's wind profile, which `free_stream` follows.
    pub free_wind: Option<WindProfile>,
    /// The roughness length of the ground under a wind with gusts, m: it is a mirror plane that takes its friction off
    /// the air in the lowest cells. None: the ground takes none.
    pub rough_ground: Option<f64>,
}

impl TunnelFaces {
    /// The faces without a setup ([`TUNNEL_FACES`]): the free stream at `speed` along +X, also on
    /// the four sides.
    pub fn legacy(speed: f64) -> TunnelFaces {
        let v = [speed, 0.0, 0.0];
        TunnelFaces { kinds: TUNNEL_FACES, velocity: [[v; 2]; 3], free_stream: v, wind: [[None; 2]; 3], free_wind: None, rough_ground: None }
    }

    /// The faces with a damping layer: a face a wind profile comes in through has none, as the
    /// layer's extra viscosity would smear the profile's shear on the way in (given here as
    /// periodic, which takes none). In still air no face has one: the slow stream that a plume draws in through the open sides of a room
    /// would have to be pulled through it.
    fn damped(&self) -> [[Face; 2]; 3] {
        let none = |a: usize, s: usize| self.still() || self.kinds[a][s] == Face::Velocity && self.wind[a][s].is_some();
        std::array::from_fn(|a| std::array::from_fn(|s| if none(a, s) { Face::Periodic } else { self.kinds[a][s] }))
    }

    /// Whether the air stands still in the whole tunnel, but for what its parts and its zones do to it.
    pub(crate) fn still(&self) -> bool {
        let comes_in = |a: usize, s: usize| self.kinds[a][s] == Face::Velocity && self.velocity[a][s] != [0.0; 3];
        self.free_stream == [0.0; 3] && !(0..3).any(|a| comes_in(a, 0) || comes_in(a, 1))
    }

    /// What of the faces decides how the lattice looks: their kinds, and those a wind comes in
    /// through (no damping layer).
    pub fn mesh_shape(&self) -> MeshShape {
        (self.kinds, self.damped())
    }

    /// The height of the floor's plane (m) of a tunnel on `grid`: half a cell above the first layer of a wall (which is
    /// solid) and half a cell below that of a mirror.
    pub(crate) fn floor(&self, grid: &Grid) -> f64 {
        match self.kinds[2][0] {
            Face::Symmetry | Face::Periodic => grid.origin[2] - 0.5 * grid.dx,
            _ => grid.origin[2] + 0.5 * grid.dx,
        }
    }

    /// The velocity in lattice units at point `p` (m) of a tunnel on `grid`, for the solver's
    /// velocity faces and the starting field: the nearest velocity face's velocity next to the
    /// tunnel's faces, the free stream inside. `scale` turns m/s into lattice units.
    fn velocity_fn(&self, grid: &Grid, scale: f64) -> crate::solver::VelocityFn {
        let (kinds, velocity, free) = (self.kinds, self.velocity, self.free_stream);
        let (wind, free_wind) = (self.wind, self.free_wind);
        // the centres of the first and the last layer of cells along each axis
        let lo = grid.origin;
        let dims = grid.dims();
        let dx = grid.dx;
        let hi = [0, 1, 2].map(|a| lo[a] + (dims[a] as f64 - 1.0) * dx);
        // the ground of a wind profile that names none
        let floor = self.floor(grid);
        Box::new(move |p| {
            let mut best: Option<(f64, [f64; 3], Option<WindProfile>)> = None;
            for a in 0..3 {
                for s in 0..2 {
                    if kinds[a][s] != Face::Velocity {
                        continue;
                    }
                    let d = if s == 0 { p[a] - lo[a] } else { hi[a] - p[a] };
                    if d <= 1.5 * dx && best.is_none_or(|(b, _, _)| d < b) {
                        best = Some((d, velocity[a][s], wind[a][s]));
                    }
                }
            }
            let (v, wind) = best.map_or((free, free_wind), |(_, v, w)| (v, w));
            // the log law's speed here over the speed at the reference height
            let k = scale * wind.map_or(1.0, |w| w.over(floor).speed(1.0, p[2]));
            v.map(|v| v * k)
        })
    }
}

/// The most a wind profile may reach in lattice units, at the top of the domain.
pub const WIND_PEAK_LAT: f64 = 0.1;

/// The lattice speed that stands for the tunnel's speed around a part of `size` (m): [`U_LAT`],
/// or less when a wind profile would take the flow at the top of the domain past
/// [`WIND_PEAK_LAT`], or a zone the flow in it ([`crate::zones`]): the speed at the reference height
/// is then slower on the lattice, and the time step shorter.
pub fn lattice_speed(o: &TunnelOpts, size: [f64; 3]) -> f64 {
    let e = extents(size, o.domain.as_ref());
    let tunnel = std::array::from_fn(|a| size[a] + e[a][0] + e[a][1]);
    let zones = if crate::zones::any(o) {
        let coarse = (o.cells >> o.refinement.levels_for(o.cells)).max(1);
        crate::zones::lattice_speed(o, tunnel, layout(size, coarse, o.domain.as_ref(), o.faces.as_ref()).1)
    } else {
        U_LAT
    };
    zones.min(wind_speed(o, tunnel[2])).min(crate::moving::lattice_speed(o)).min(crate::carried::lattice_speed(o))
}

/// The lattice speed a wind profile leaves in a tunnel `height` high (m): see [`lattice_speed`].
fn wind_speed(o: &TunnelOpts, height: f64) -> f64 {
    let Some(f) = &o.faces else { return U_LAT };
    let peak = f.wind.iter().flatten().chain([&f.free_wind]).flatten().map(|w| WindProfile { ground: None, ..*w }.speed(1.0, height)).fold(0.0, f64::max);
    if peak * U_LAT > WIND_PEAK_LAT {
        WIND_PEAK_LAT / peak
    } else {
        U_LAT
    }
}

/// The extra viscosity at the far end of a sponge zone, lattice units.
const SPONGE_VISCOSITY: f64 = 0.15;

/// Width of the sponge zone, cells.
pub fn sponge_width(cells: usize) -> usize {
    (cells / 2).max(8)
}

struct TunnelGrid {
    grid: Grid,
    size: [f64; 3],
    length: f64,
}

/// The tunnel's lattice around `mesh` (already in metres), in `domain` ([`extents`]).
fn tunnel_grid(mesh: &TriMesh, cells: usize, domain: Option<&fluidcraft_case::setup::Domain>, faces: Option<&TunnelFaces>) -> Result<TunnelGrid, String> {
    let (lo, hi) = mesh.aabb();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let l = crate::reference::reference_length(lo, hi);
    if !(l > 0.0) {
        return Err("the part has no frontal extent".into());
    }
    Ok(TunnelGrid { grid: tunnel_lattice(lo, size, cells, domain, faces), size, length: l })
}

/// The tunnel's lattice with every cell classified, for viewing the mesh without setting up
/// the solver. `mesh` is in STL units; `o.scale` converts to metres.
pub fn lattice_mesh(mesh: TriMesh, o: &TunnelOpts) -> Result<LatticeMesh, String> {
    let mesh = mesh.transformed(o.scale, [0.0; 3]);
    // with refinement this is the coarsest level
    let levels = o.refinement.levels_for(o.cells);
    let tg = tunnel_grid(&mesh, o.cells >> levels, o.domain.as_ref(), o.faces.as_ref())?;
    let lat = match o.collision {
        Collision::Trt => &D3Q19,
        Collision::Cumulant => &D3Q27,
    };
    let sponge = coarse_sponge(o.cells, levels);
    // the refinement boxes the run starts with (the solver builds the same ones)
    let (lo, hi) = mesh.aabb();
    let kinds = o.faces.as_ref().map_or(TUNNEL_FACES, |f| f.kinds);
    let (regions, grids) = refine_regions(tg.grid, &kinds, lo, hi, tg.length, levels, o.refinement.reach(), sponge)?;
    // what each cell is and whose, twice while it is worked out
    let takes = (level_cells(&grids).0 as u64).saturating_mul(4);
    if let Some(left) = Left::now().filter(|left| left.fit(takes) != Fit::Ram) {
        return Err(format!("the grid is too large to show: it takes {} of memory and this computer has {} left", memory::size(takes), memory::size(left.ram)));
    }
    let obstacles = vec![Obstacle { shape: Box::new(mesh), measure: true }];
    let mut m = LatticeMesh::build_refined(tg.grid, &regions, kinds, &obstacles, damped_layers(o.cells, levels), lat)?;
    if let Some(f) = &o.faces {
        m.sponge_only(f.damped());
    }
    Ok(m)
}

/// Sponge width on the coarsest level, cells: the same physical width as without refinement.
fn coarse_sponge(cells: usize, levels: usize) -> usize {
    if levels == 0 {
        sponge_width(cells)
    } else {
        (sponge_width(cells) >> levels).max(2)
    }
}

/// How many layers of the coarsest level the sponge reaches into, the outermost included. The last
/// of them has so little of it that a box of finer cells may come as near as [`coarse_sponge`] says.
fn damped_layers(cells: usize, levels: usize) -> usize {
    ((sponge_width(cells) as f64 - 0.5) / (1u64 << levels) as f64 + 0.5).ceil() as usize
}

/// The refinement boxes around a part spanning `lo..hi` (m) with reference length `l`, in a tunnel
/// with the sides `faces`: box j in level j−1's cells. The finest box reaches `margin` lengths around
/// the part and `wake` lengths behind that; each coarser box twice as far. A box stays 2 cells inside
/// its parent and clear of the coarsest level's sponge, but for a closed side of the tunnel (its
/// ground, a wall, a mirror): it goes all the way to one of those that it comes near.
#[allow(clippy::too_many_arguments)]
fn refine_regions(base: Grid, faces: &[[Face; 2]; 3], lo: [f64; 3], hi: [f64; 3], l: f64, levels: usize, [margin, wake]: [f64; 2], sponge: usize) -> Result<(Vec<Region>, Vec<Grid>), String> {
    // (its outermost cells are the edge, and the flow by the part needs some on this side of that)
    let least = (8.0 * base.dx / (1u64 << levels) as f64).min(0.5 * l);
    let mut regions = vec![];
    let (mut grids, mut on) = (vec![base], vec![refine::sides(faces)]);
    for j in 1..=levels {
        let k = (1u64 << (levels - j)) as f64;
        let m = (margin * l).max(least) * k;
        let around = (lo.map(|x| x - m), [hi[0] + wake * l * k + m, hi[1] + m, hi[2] + m]);
        let edge = if j == 1 { sponge + 2 } else { 2 };
        regions.push(refine::snap(&grids[j - 1], &on[j - 1], around, edge));
        (grids, on) = refine::nest(base, faces, &regions).map_err(|_| format!("refinement level {j} does not fit in the tunnel; use fewer levels"))?;
    }
    if levels > 0 {
        holds_part(&grids[levels], &on[levels], lo, hi, sponge)?;
    }
    Ok((regions, grids))
}

/// Refuse boxes whose finest grid, which stands on the sides `on` of the domain, does not hold the
/// part spanning `lo..hi`: only that level has the part in it, so what lies outside is neither in
/// the flow nor in the forces. The outermost layer of cells is filled from the coarser grid, so the
/// part must lie inside it. A box is cut short at the damping layer's distance from every side of
/// the domain where the flow comes in or goes out.
fn holds_part(finest: &Grid, on: &refine::Sides, lo: [f64; 3], hi: [f64; 3], sponge: usize) -> Result<(), String> {
    const SIDES: [[&str; 2]; 3] = [["upstream of", "downstream of"], ["beyond the −Y side of", "beyond the +Y side of"], ["below", "above"]];
    let d = finest.dims();
    for a in 0..3 {
        let last = finest.origin[a] + (d[a] - 1) as f64 * finest.dx;
        let side = if on[a][0].is_none() && lo[a] <= finest.origin[a] {
            SIDES[a][0]
        } else if on[a][1].is_none() && hi[a] >= last {
            SIDES[a][1]
        } else {
            continue;
        };
        return Err(format!(
            "grid refinement cannot hold the part: it reaches {side} the finest refinement box, which stays {} coarse cells clear of the sides where the flow comes in or goes out, so the flow and the forces would miss it. Turn the refinement off (with more cells across for a finer grid), or give the domain more room on that side",
            sponge + 2
        ));
    }
    Ok(())
}

/// The grid of every level for a part of `size` (m), coarsest first, without building
/// anything: what the mesh panel and preflight show.
pub fn level_grids(size: [f64; 3], o: &TunnelOpts) -> Result<Vec<Grid>, String> {
    let levels = o.refinement.levels_for(o.cells);
    let coarse = o.cells >> levels;
    let l = size[1].max(size[2]);
    if !(l > 0.0) {
        return Err("the part has no frontal extent".into());
    }
    let base = tunnel_lattice([0.0; 3], size, coarse, o.domain.as_ref(), o.faces.as_ref());
    let faces = o.faces.as_ref().map_or(TUNNEL_FACES, |f| f.kinds);
    Ok(refine_regions(base, &faces, [0.0; 3], size, l, levels, o.refinement.reach(), coarse_sponge(o.cells, levels))?.1)
}

/// Cells of all levels together and cell updates per coarse step (level j steps 2^j times).
pub fn level_cells(grids: &[Grid]) -> (usize, usize) {
    grids.iter().enumerate().fold((0usize, 0usize), |(n, w), (j, g)| (n.saturating_add(g.n()), w.saturating_add(g.n().saturating_mul(1 << j))))
}

/// The grids a run of `o` around a part of `size` (m) has, coarsest first: those of its levels, or that of the whole tunnel
/// on the finest where the finer ones do not fit, which the run says itself ([`level_grids`]).
pub fn grids_of(size: [f64; 3], o: &TunnelOpts) -> Vec<Grid> {
    level_grids(size, o).unwrap_or_else(|_| vec![tunnel_lattice([0.0; 3], size, o.cells, o.domain.as_ref(), o.faces.as_ref())])
}

/// The cells of a grid of `dims`, counted as [`Grid::n`] does.
pub fn cells_in(dims: [usize; 3]) -> usize {
    dims.into_iter().fold(1, usize::saturating_mul)
}

/// The most cells across the part, fewer than `across`, whose grid `fits`; 0 when none does.
pub(crate) fn most_across(across: usize, fits: impl Fn(usize) -> bool) -> usize {
    let (mut most, mut more) = (0, across);
    while more - most > 1 {
        let cells = most + (more - most) / 2;
        if fits(cells) {
            most = cells;
        } else {
            more = cells;
        }
    }
    most
}

/// The memory a run on `cells` cells takes, bytes ([`bytes_per_cell`], and what each cell keeps of
/// the zones in the flow, of its eddies, of the mean of the flow and of what the fluid carries).
pub fn memory_of(cells: usize, o: &TunnelOpts) -> u64 {
    let zones = if crate::zones::any(o) { 4 } else { 0 };
    // (the mean of the strain, six numbers)
    let eddies = if eddies_over_the_mean(o) { 24 } else { 0 };
    let means = if o.means.is_some() { 4 * (crate::solver::means::OF_THE_FLOW + 2 * o.carries.things.len()) } else { 0 };
    (cells as u64).saturating_mul((bytes_per_cell(o.collision, o.precision) + zones + eddies + means + crate::carried::bytes_per_cell(o)) as u64)
}

/// Whether there is room for the mean of the flow besides a grid of `cells` in all in what is `left` of the computer's memory. (A system that
/// does not tell has room.)
fn room_beside_the_grid(cells: usize, o: &TunnelOpts, left: Option<Left>) -> bool {
    left.is_none_or(|left| left.fit(memory_of(cells, o)) == Fit::Ram)
}

/// Whether a run keeps the mean of its flow on a card that has `room` for some numbers of bytes and not for others. The grid takes `with`
/// it, or `without` it. An error where there is no room for that either.
#[cfg(any(feature = "gpu", test))]
fn room_for_means(with: u64, without: u64, room: impl Fn(u64) -> Result<bool, String>) -> Result<bool, String> {
    if room(with)? {
        return Ok(true);
    }
    if with > without && room(without)? {
        return Ok(false);
    }
    Err(format!("the graphics card has no room for the {} that the grid takes", memory::size(without)))
}

/// Whether a run keeps the mean of its flow on a card that binds at most `most` bytes in one buffer, where the largest level's mean takes
/// `biggest` of them. The grid takes `with` the mean, or `without` it, of the memory that `room` answers for.
#[cfg(any(feature = "gpu", test))]
fn keeps_means_on_card(with: u64, without: u64, biggest: u64, most: u64, room: impl Fn(u64) -> Result<bool, String>) -> Result<bool, String> {
    if biggest > most {
        // (a level keeps its mean in one buffer, where its populations are split over as many as they need: with five things that the air
        // carries the mean of a cell is larger than its populations, so the mean alone can be too large to bind on a grid that runs)
        return room_for_means(without, without, room).map(|_| false);
    }
    room_for_means(with, without, room)
}

/// What is wrong when the grid of `o` around a part of `size` (m) takes more memory than is
/// `left`, with the largest grid that fits, in words: that it cannot run ([`Fit::No`]), or only
/// with the disk as memory ([`Fit::Swap`]). `None` when it fits, and for a grid that cannot be laid
/// out ([`level_grids`] says why). The mean of the flow over time is not counted: a run does without it where it has no room
/// ([`room_beside_the_grid`]).
pub fn memory_problem(size: [f64; 3], o: &TunnelOpts, left: Left) -> Option<(Fit, String)> {
    let o = &TunnelOpts { means: None, ..o.clone() };
    let need = |cells: usize| level_grids(size, &TunnelOpts { cells, ..o.clone() }).ok().map(|g| memory_of(level_cells(&g).0, o));
    let takes = need(o.cells)?;
    let fit = left.fit(takes);
    if fit == Fit::Ram {
        return None;
    }
    let instead = match most_across(o.cells, |cells| need(cells).is_some_and(|n| n <= left.ram)) {
        0..4 => "a shorter part or a smaller domain takes less".to_string(),
        most if o.refinement.is_off() => format!("up to {most} cells across the part fit, or more with grid refinement, which has them only around the part"),
        most => format!("up to {most} cells across the part fit"),
    };
    let (takes, ram) = (memory::size(takes), memory::size(left.ram));
    let words = match fit {
        Fit::No => format!("the grid takes {takes} of memory and this computer has {ram} left, so it cannot run here: {instead}"),
        _ => format!("the grid takes {takes} of memory and this computer has {ram} left: the disk stands in for the rest, which makes the run many times slower ({instead})"),
    };
    Some((fit, words))
}

/// The moment about the origin of force `f` whose moment about `p` is `m`: M_0 = M_p + p × F.
pub fn about_origin(p: [f64; 3], f: [f64; 3], m: [f64; 3]) -> [f64; 3] {
    [m[0] + p[1] * f[2] - p[2] * f[1], m[1] + p[2] * f[0] - p[0] * f[2], m[2] + p[0] * f[1] - p[1] * f[0]]
}

/// One averaged force report.
#[derive(Clone, Debug)]
pub struct Sample {
    pub step: usize,
    /// Physical time, s.
    pub time: f64,
    /// Force on the part averaged over the sample's steps, N.
    pub force: [f64; 3],
    /// Its moment about the origin of the part's frame, averaged the same way, N m.
    pub moment: [f64; 3],
    pub cd: f64,
    /// Point probes at the sample's last step: (`ProbeSpec::key`, value); key 0 = empty.
    pub probes: [(u64, f64); crate::case::MAX_PROBES],
    /// Reports on named surfaces: (`SurfaceLoadSpec::key`, value); key 0 = empty. The lattice gives them
    /// averaged over the sample like `force`, the finite-volume solver at the sample's last step. NaN for a
    /// report no surface matches.
    pub loads: [(u64, f64); crate::case::MAX_SURFACE_REPORTS],
    /// The largest and the mean flow Courant number of the cells at the sample's last step, from the
    /// finite-volume solver's runs in time; NaN for any other run.
    pub courant: [f64; 2],
    /// Values of the reports computed on boundary faces and derived parts (surface statistics,
    /// pressure drops): ([`crate::case::Report::solver_key`], value), as many as the case has.
    /// The finite-volume solvers give them at the sample's last step; empty for the lattice.
    /// In a stored run also the probes and the loads its slots have no room for, by their keys:
    /// the slots are those of the reports it started with.
    pub surface_stats: Vec<(u64, f64)>,
}

impl Sample {
    /// One sample for stretches of a run in a row, each with its steps: means of what is averaged over a
    /// stretch, and the last one's values of what is read at its end.
    fn joined(parts: &[(usize, Sample)]) -> Sample {
        let mut s = parts.last().expect("a stretch").1.clone();
        if parts.len() > 1 {
            let steps = parts.iter().map(|(n, _)| *n as f64).sum::<f64>();
            let mean = |of: &dyn Fn(&Sample) -> f64| parts.iter().map(|(n, p)| *n as f64 * of(p)).sum::<f64>() / steps;
            s.force = std::array::from_fn(|a| mean(&|p| p.force[a]));
            s.moment = std::array::from_fn(|a| mean(&|p| p.moment[a]));
            s.cd = mean(&|p| p.cd);
            for (k, l) in s.loads.iter_mut().enumerate() {
                l.1 = mean(&|p| p.loads[k].1);
            }
        }
        s
    }

    /// The value of the probe with key `key`, NaN when this sample has none.
    pub fn probe(&self, key: u64) -> f64 {
        self.probes.iter().chain(&self.surface_stats).find(|(k, _)| *k == key).map_or(f64::NAN, |(_, v)| *v)
    }

    /// Probe values of `specs` (in order) as a sample's slots.
    pub fn probe_slots(specs: &[crate::case::ProbeSpec], values: &[f64]) -> [(u64, f64); crate::case::MAX_PROBES] {
        let mut out = [(0, f64::NAN); crate::case::MAX_PROBES];
        for (o, (s, v)) in out.iter_mut().zip(specs.iter().zip(values)) {
            *o = (s.key(), *v);
        }
        out
    }

    /// The value of the report on named surfaces with key `key`, NaN when this sample has none.
    pub fn load(&self, key: u64) -> f64 {
        self.loads.iter().chain(&self.surface_stats).find(|(k, _)| *k == key).map_or(f64::NAN, |(_, v)| *v)
    }

    /// The value of the surface statistic with [`crate::case::Report::solver_key`] `key`, NaN
    /// when this sample has none.
    pub fn surface_stat(&self, key: u64) -> f64 {
        self.surface_stats.iter().find(|(k, _)| *k == key).map_or(f64::NAN, |(_, v)| *v)
    }

    /// Values of the reports on named surfaces `specs` (in order) as a sample's slots.
    pub fn load_slots(specs: &[crate::case::SurfaceLoadSpec], values: &[f64]) -> [(u64, f64); crate::case::MAX_SURFACE_REPORTS] {
        let mut out = [(0, f64::NAN); crate::case::MAX_SURFACE_REPORTS];
        for (o, (s, v)) in out.iter_mut().zip(specs.iter().zip(values)) {
            *o = (s.key(), *v);
        }
        out
    }
}

/// A field that a run reads at a point at the end of every chunk ([`TunnelCase::set_field_probes`]).
#[derive(Clone, Debug, PartialEq)]
pub struct FieldProbe {
    /// The key a sample has its value under ([`Sample::surface_stats`]).
    pub key: u64,
    pub at: [f64; 3],
    pub field: fluidcraft_case::scene::FieldRef,
}

/// What of the lattice such a field is.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Reads {
    Flow(crate::case::ProbeQuantity),
    Carried(crate::carried::Shown),
    /// A part of a field of the flow over time.
    OverTime(OverTime, Component),
    /// What the fluid carries, in the mean over time.
    CarriedOverTime(crate::carried::Shown),
}

/// A wind tunnel that is set up and ready to run.
pub struct TunnelCase {
    pub sim: Sim,
    /// From when on it takes the mean of the flow, and after how many steps the flow should have settled. None: it takes none.
    means: Option<(MeansFrom, usize)>,
    pub dims: [usize; 3],
    /// Part size, m.
    pub size: [f64; 3],
    /// Reference length (largest frontal dimension), m.
    pub length: f64,
    pub frontal_area: f64,
    pub re: f64,
    pub dx: f64,
    pub dt: f64,
    pub tau: f64,
    pub les: bool,
    /// What the turbulence model is called ([`les_name`]).
    pub les_name: &'static str,
    /// The walls take the friction of the law of the wall.
    pub wall_law: bool,
    /// Lattice inlet speed.
    pub u_lat: f64,
    /// The colour scale of the quick pictures of the flow goes up to 1.6 times this, in lattice units ([`TunnelOpts::picture_top`]).
    picture_speed: f32,
    pub total_steps: usize,
    pub step: usize,
    /// This is the simplified run that initialises another case.
    pub is_precursor: bool,
    /// Grid cells across the part.
    pub cells_across: usize,
    /// The cells its pictures cut through, across Y and across Z ([`picture_plane`]).
    cuts: [usize; 2],
    /// How the flow field was initialised (text for the output window).
    pub init_note: String,
    /// What the user has to know before trusting the results: parts too thin for the cells.
    pub warnings: Vec<String>,
    speed: f64,
    rho: f64,
    force_scale: f64,
    /// Steps whose results have been collected (`step` counts submitted ones).
    collected: usize,
    /// Planes pictured at the end of each chunk in flight.
    planes: std::collections::VecDeque<Planes>,
    /// Cells of all levels, and cell updates per coarse step.
    cell_counts: (usize, usize),
    /// Solution-driven refinement: settings and coarse steps between checks.
    adapt: Option<(crate::refine::Adapt, usize)>,
    /// Step of the last check.
    last_regrid: usize,
    /// Steps each sample is over (see [`TunnelCase::sample_every`]); 0: every chunk is a sample.
    sampling: usize,
    /// Point probes read at the end of every chunk (see [`TunnelCase::set_probes`]).
    probes: Vec<crate::case::ProbeSpec>,
    /// Fields read at a point then, each with its key (see [`TunnelCase::set_field_probes`]).
    field_probes: Vec<(u64, [f64; 3], Reads)>,
    /// Reports on named surfaces read at the end of every chunk (see [`TunnelCase::set_surface_reports`]).
    surface_specs: Vec<crate::case::SurfaceLoadSpec>,
    /// Per report, the rows of the chunks' surface loads it takes in.
    surface_cover: Vec<Vec<u32>>,
    /// Points whose mean wind the run measures (see [`TunnelCase::measure_wind`]).
    wind: Option<WindPoints>,
    /// Regrids that changed the grid: step and what changed (for the output window).
    pub regrids: Vec<(usize, crate::refine::RegridReport)>,
    /// The physics zones in the flow.
    zones: crate::zones::TunnelZones,
    /// What the fluid carries, and how it is shown.
    carries: crate::carried::Carries,
}

/// Points whose mean wind a run measures.
struct WindPoints {
    mean: MeanWind,
    /// Whether each point is in the flow, not in a solid or outside the tunnel.
    in_flow: Vec<bool>,
    /// Per level, the cells the points it holds are read from.
    cells: Vec<Vec<u32>>,
}

/// A collected chunk: its sample, pictures and residuals.
pub type Collected = (Sample, Pictures, Option<Vec<fluidcraft_case::Residual>>);

/// Where a quick picture of the flow cuts across one axis: through the `middle` of the domain, or through that of the
/// parts, from `part[0]` to `part[1]`, where the first passes beside them, as far above a car on its road.
pub fn picture_plane(middle: f64, part: [f64; 2]) -> f64 {
    if part[0] <= middle && middle <= part[1] {
        middle
    } else {
        0.5 * (part[0] + part[1])
    }
}

/// Which picture planes to read back with a chunk ([`picture_plane`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Planes {
    /// The plane across Z (x horizontal, y vertical).
    pub xy: bool,
    /// The plane across Y (x horizontal, z vertical).
    pub xz: bool,
}

impl Planes {
    pub fn any(self) -> bool {
        self.xy || self.xz
    }
}

/// Velocity pictures taken at the end of a chunk.
#[derive(Default)]
pub struct Pictures {
    pub xy: Option<output::Image>,
    pub xz: Option<output::Image>,
}

/// Why a case could not be set up: the GPU could not be used for it (the CPU may still be able to run it), or the
/// case cannot be set up on any device (a part without extent, a refinement that does not fit, ...).
#[derive(Debug, Clone, PartialEq)]
enum SetupError {
    Device(String),
    Case(String),
}

impl From<String> for SetupError {
    fn from(message: String) -> SetupError {
        SetupError::Case(message)
    }
}

impl From<SetupError> for String {
    fn from(e: SetupError) -> String {
        match e {
            SetupError::Device(m) | SetupError::Case(m) => m,
        }
    }
}

/// The parts of a mesh, to see which of them the lattice has no cells for.
struct ThinParts {
    cover: fluidcraft_mesh::coverage::Coverage,
    names: Vec<String>,
    /// For each triangle its part, an index into `names`.
    part: Vec<usize>,
}

impl ThinParts {
    fn of(mesh: &TriMesh, dx: f64) -> ThinParts {
        let mut names: Vec<String> = vec![];
        // the surfaces of a part ("Part/surface") together: they are one solid
        let mut index = |name: &str| {
            let name = name.split('/').next().unwrap_or(name);
            names.iter().position(|n| n == name).unwrap_or_else(|| {
                names.push(name.into());
                names.len() - 1
            })
        };
        let of_surface: Vec<usize> = mesh.surface_names().iter().map(|n| index(n)).collect();
        if of_surface.is_empty() {
            index("the part");
        }
        let part = (0..mesh.tris.len()).map(|t| mesh.group_of(t).map_or(0, |g| of_surface[g])).collect();
        ThinParts { cover: fluidcraft_mesh::coverage::Coverage::new(&mesh.tris, |_| dx), names, part }
    }

    /// What `solver`, the finest grid level, lost of the parts, in words. An error when it lost all
    /// of them: the run would go on without the part. `cells` is across the part.
    fn lost(self, solver: &Solver, cells: usize) -> Result<Vec<String>, String> {
        let grid = &solver.grid;
        let in_flow: Vec<bool> = self
            .cover
            .within()
            .iter()
            .map(|p| {
                let c = [0, 1, 2].map(|a| ((p[a] - grid.origin[a]) / grid.dx).round());
                let held = (0..3).all(|a| c[a] >= 0.0 && c[a] < grid.dims()[a] as f64);
                held && !crate::solver::is_solid(solver.flags[grid.idx(c[0] as usize, c[1] as usize, c[2] as usize)])
            })
            .collect();
        let lost = self.cover.lost(&in_flow, |t| self.part[t]);
        // cells as large as it is thick leave holes in a plate that is not along the grid: two across
        let fix = |thickness: f64| {
            let across = (2.0 * grid.dx / thickness * cells as f64).ceil();
            format!("It takes {across} cells across the body to have it in the mesh; the finite-volume solver can have finer cells on it alone (a surface control)")
        };
        let words: Vec<String> = lost.iter().map(|l| l.say(&self.names[l.group], fix)).collect();
        if !lost.is_empty() && lost.len() == self.names.len() && lost.iter().all(|l| l.whole()) {
            return Err(words.join("; "));
        }
        Ok(words)
    }
}

/// Refuse a grid that takes more memory than this computer has left; a warning, in words, when it
/// fits only with the disk as memory. Without this the program would end on it, with every open case.
fn fits(size: [f64; 3], o: &TunnelOpts) -> Result<Option<String>, String> {
    match Left::now().and_then(|left| memory_problem(size, o, left)) {
        Some((Fit::No, e)) => Err(e),
        w => Ok(w.map(|(_, w)| w)),
    }
}

/// Where the walls and mirrors at the sides of a tunnel lie, along Y and Z, whose fluid reaches from `lo` to `hi`; None at
/// the other sides, which the flow may cross.
fn closed_sides((lo, hi): (V3, V3), kinds: &[[Face; 2]; 3]) -> [[Option<f64>; 2]; 2] {
    let closed = |side: Face| matches!(side, Face::Wall | Face::Symmetry);
    [1, 2].map(|a| [closed(kinds[a][0]).then_some(lo[a]), closed(kinds[a][1]).then_some(hi[a])])
}

/// A weak swirl for a flow to start with, of the speed `by` across the wind: it turns once in four lengths `l` along the
/// wind, fades a length away from the line through `middle`, and comes to rest at the sides `closed` to the flow.
fn swirl(by: f64, middle: V3, l: f64, closed: [[Option<f64>; 2]; 2]) -> impl Fn(V3) -> V3 + Sync {
    move |p| {
        let d: V3 = std::array::from_fn(|a| (p[a] - middle[a]) / l);
        let (sin, cos) = (0.25 * std::f64::consts::TAU * d[0]).sin_cos();
        let fade = by * (-(d[1] * d[1] + d[2] * d[2])).exp();
        let across = |a: usize| closed[a - 1].iter().flatten().fold(fade, |v, side| v * (2.0 * (p[a] - side).abs() / l).min(1.0));
        [0.0, across(1) * sin, across(2) * cos]
    }
}

impl TunnelCase {
    pub fn from_stl(o: &TunnelOpts, gpu: bool) -> Result<TunnelCase, String> {
        TunnelCase::new(read_part_whole(o)?.mesh(), o, gpu)
    }

    /// Set up the tunnel around `mesh` (in STL units; `o.scale` converts to metres). With
    /// [`InitMode::Precursor`] this starts from the free stream; use [`TunnelCase::precursor`]
    /// and [`TunnelCase::from_precursor`] to run the simplified model first.
    pub fn new(mesh: TriMesh, o: &TunnelOpts, gpu: bool) -> Result<TunnelCase, String> {
        TunnelCase::build(mesh, o, gpu, None, None).map_err(String::from)
    }

    /// The simplified run that initialises `o`, or `None` when `o` does not use one. It is
    /// laminar (no turbulence model) with the Reynolds number capped by
    /// [`PrecursorOpts::max_reynolds`] and by stability, on the precursor's grid and model.
    pub fn precursor(mesh: TriMesh, o: &TunnelOpts, gpu: bool) -> Result<Option<TunnelCase>, String> {
        TunnelCase::precursor_setup(mesh, o, gpu).map_err(String::from)
    }

    /// [`TunnelCase::precursor`] with the kind of failure kept (see [`SetupError`]).
    fn precursor_setup(mesh: TriMesh, o: &TunnelOpts, gpu: bool) -> Result<Option<TunnelCase>, SetupError> {
        let Some(mut po) = o.precursor() else { return Ok(None) };
        let (lo, hi) = mesh.aabb();
        // told before the simplified run, not after it
        fits(std::array::from_fn(|a| (hi[a] - lo[a]) * o.scale), o)?;
        // its coarser grid keeps the boxes further from the sides than the full run's: where
        // they would miss the part, the simplified run goes without them
        if level_grids(std::array::from_fn(|a| (hi[a] - lo[a]) * po.scale), &po).is_err() {
            po.refinement = RefineOpts::default();
        }
        let u_lat = lattice_speed(&po, std::array::from_fn(|a| (hi[a] - lo[a]) * po.scale));
        TunnelCase::build(mesh, &po, gpu, Some(o.precursor_re_cap(u_lat)), None).map(Some)
    }

    /// The full case of `o`, started from the velocity and pressure field of a finished
    /// precursor (interpolated onto this grid). The precursor is dropped before the full case
    /// takes its memory on the device.
    pub fn from_precursor(mesh: TriMesh, o: &TunnelOpts, gpu: bool, pre: TunnelCase) -> Result<TunnelCase, String> {
        TunnelCase::build(mesh, o, gpu, None, Some(pre)).map_err(String::from)
    }

    fn build(mesh: TriMesh, o: &TunnelOpts, gpu: bool, re_cap: Option<f64>, seed: Option<TunnelCase>) -> Result<TunnelCase, SetupError> {
        // the simplified run that initialises another case measures nothing per surface (one that moves, or that fluid comes
        // out of, keeps its name)
        let mesh = if re_cap.is_some() && o.moving.is_empty() && o.carries.mouths.is_empty() { mesh.without_groups() } else { mesh };
        let mesh = mesh.transformed(o.scale, [0.0; 3]);
        // with refinement, `o.cells` is across the part on the finest level
        let levels = o.refinement.levels_for(o.cells);
        let coarse = o.cells >> levels;
        let TunnelGrid { grid, size, length: l } = tunnel_grid(&mesh, coarse, o.domain.as_ref(), o.faces.as_ref())?;
        let slow = fits(size, o)?;
        let (dims, dx) = (grid.dims(), grid.dx);
        let dx_fine = dx / (1u64 << levels) as f64;
        // the same reference area as every solver's coefficients (crate::reference)
        let area = crate::reference::projected_area(&mesh.tris, crate::reference::DRAG);
        let (mesh_lo, mesh_hi) = mesh.aabb();
        let thin = re_cap.is_none().then(|| ThinParts::of(&mesh, dx_fine));

        let re_full = o.speed * l / o.nu;
        let re = re_cap.map_or(re_full, |c| re_full.min(c));
        let u = lattice_speed(o, size);
        // the lattice viscosity doubles with each level; the finest level resolves the part
        // and decides on LES (coarser levels with τ < 0.51 get it on their own, see refine)
        let nu_lat = u * coarse as f64 / re;
        let tau = 3.0 * nu_lat * (1u64 << levels) as f64 + 0.5;
        // the precursor is laminar by definition; its Reynolds cap keeps τ ≥ 0.51
        let les = re_cap.is_none() && takes_les(tau);
        // the outer faces as the setup's boundaries make them; the speed is the free stream's
        let faces = o.faces.clone().unwrap_or_else(|| TunnelFaces::legacy(o.speed));
        let to_lattice = if o.speed > 0.0 { u / o.speed } else { 0.0 };
        let wall_law = les && takes_law(o.wall_treatment, tau, re);
        let (mut walls, mut told) = crate::moving::on_lattice(o, &faces.kinds, &mesh, to_lattice, wall_law);
        let dt = dx * u / o.speed;
        let carried = o.carries.on_lattice(&faces, &mesh, &grid, dt, levels as u32)?;
        walls.mouths = carried.mouths;
        told.extend(carried.notes);
        let setup = Setup {
            collision: o.collision,
            grid,
            faces: faces.kinds,
            nu: nu_lat,
            smagorinsky: les.then_some(0.14),
            obstacles: vec![Obstacle { shape: Box::new(mesh), measure: true }],
            velocity: faces.velocity_fn(&grid, to_lattice),
            ramp_steps: if o.init.mode == InitMode::Rest && seed.is_none() { (dims[0] as f64 / u * 0.5) as usize } else { 0 },
            incompressible: true,
            // absorb pressure waves and eddies before they reach the tunnel walls and outlet
            sponge: Some((sponge_width(o.cells), SPONGE_VISCOSITY)),
            precision: o.precision,
        };
        let sponge = coarse_sponge(o.cells, levels);
        let mut adapt = None;
        let mut solver = if levels == 0 {
            Refined::single(Solver::with_moving_walls(setup, &walls))
        } else {
            let (regions, _) = refine_regions(grid, &faces.kinds, mesh_lo, mesh_hi, l, levels, o.refinement.reach(), sponge)?;
            if o.refinement.dynamic {
                // every box keeps the part with its margin; the wake is up to the flow
                let (_, keep) = refine_regions(grid, &faces.kinds, mesh_lo, mesh_hi, l, levels, [o.refinement.margin, 0.0], sponge)?;
                let r = &o.refinement;
                let a = crate::refine::Adapt {
                    criterion: r.criterion,
                    threshold: r.threshold,
                    u_ref: u,
                    max_cells: (r.max_cells_m * 1e6) as usize,
                    keep: keep[1..].iter().map(crate::refine::grid_bounds).collect(),
                    clear: sponge + 2,
                };
                let every = ((r.interval * dims[0] as f64 / u) as usize).max(1);
                adapt = Some((a, every));
            }
            Refined::with_moving_walls(setup, &regions, || faces.velocity_fn(&grid, to_lattice), &walls)?
        };
        if eddies_over_the_mean(o) && re_cap.is_none() {
            let fastest = to_lattice * o.speed.hypot(o.carries.peak);
            solver.set_shear_improved(EDDIES_SWING * std::f64::consts::TAU / 3f64.sqrt() * fastest / coarse as f64);
        }
        let mut warnings = thin.map_or(Ok(vec![]), |t| t.lost(solver.finest(), o.cells))?;
        warnings.extend(slow);
        // (the full case says it, not the simplified run before it)
        warnings.extend(told.into_iter().filter(|_| re_cap.is_none()));
        // no damping layer where a wind profile comes in or the air stands still ([`TunnelFaces::damped`]), and on larger
        // cells one that is as deep and as strong
        if faces.damped() != faces.kinds || levels > 0 {
            solver.levels[0].solver.set_sponge(faces.damped(), sponge_width(o.cells), SPONGE_VISCOSITY, 1 << levels);
        }
        if faces.still() {
            solver.levels[0].solver.calm_outside();
        }
        // (the simplified run before the full case has a steady wind)
        let averaged = 0.5 * o.flow_throughs * dims[0] as f64 * dx;
        let turbulent = crate::gusts::of(&faces, &grid, dt, averaged).filter(|_| re_cap.is_none());
        let (gusts, ground) = turbulent.map_or((None, None), |t| {
            warnings.extend(t.notes);
            (Some(t.gusts), t.ground)
        });
        let (mut zones, acting, notes) = crate::zones::TunnelZones::new(o, ground, dx, dt, u)?;
        if !zones.is_empty() {
            solver.set_zones(acting);
            let on = zones.on_lattice(&solver, &faces)?;
            // (the full case says it, not the simplified run before it)
            if re_cap.is_none() {
                warnings.extend(notes.into_iter().chain(on));
            }
        }
        solver.set_gusts(gusts.as_ref());
        // (nor does the fluid of the simplified run carry anything)
        if re_cap.is_none() && !carried.what.is_empty() {
            solver.set_carried(&carried.what, &carried.sources, &carried.comes);
            warnings.extend(o.carries.placed(&carried.whose, &solver.sources_on(), dx)?);
        }
        let total_steps = (o.flow_throughs * dims[0] as f64 / u) as usize;
        // (nobody asks for the mean of the simplified run)
        let asked = o.means.filter(|_| re_cap.is_none());
        let cells: usize = solver.levels.iter().map(|l| l.solver.grid.n()).sum();
        let room = asked.is_none() || room_beside_the_grid(cells, o, Left::now());
        if !room {
            warnings.push("this computer's memory has no room for the mean of the flow over time, so the run goes without it. It has room with fewer cells".into());
        }
        #[cfg_attr(not(feature = "gpu"), allow(unused_mut))]
        let mut means = asked.filter(|_| room).map(|from| {
            let fastest = to_lattice * o.speed.hypot(o.carries.peak);
            let longest = dims[0].max(dims[1]).max(dims[2]) as f64;
            let settled = if faces.still() { 10.0 * longest / fastest } else { ScaleResolving::WASH_OUT_FLOW_THROUGHS * dims[0] as f64 / u } as usize;
            // a look for every other cell that the fastest of it goes: an eddy is larger than that
            solver.keep_means(crate::solver::Looks { from: 0, every: (2.0 / fastest).round().clamp(1.0, 50.0) as usize });
            (from, settled)
        });
        if o.init.disturbance > 0.0 && seed.is_none() {
            let middle = std::array::from_fn(|a| 0.5 * (mesh_lo[a] + mesh_hi[a]));
            let closed = closed_sides(solver.levels[0].solver.room(), &faces.kinds);
            solver.stir(swirl(o.init.disturbance.min(MOST_DISTURBANCE) * u, middle, l, closed));
        }
        let init_note = match seed {
            Some(mut pre) => {
                let s = pre.sim.levels();
                solver.set_equilibrium(|p| s.sample_moments(p));
                format!(
                    "initialised from a simplified run: {}, laminar, Re = {:.0}, {} cells across, {:.2} flow-throughs",
                    collision_name(s.levels[0].solver.collision),
                    pre.re,
                    pre.cells_across,
                    pre.step as f64 * pre.u_lat / pre.dims[0] as f64
                )
            }
            None if re_cap.is_some() => format!("simplified run: laminar, Re capped at {re:.0} (full case Re = {re_full:.0}), starting from the free stream"),
            None => match (o.carries.stirred(&faces, dx_fine), o.init.mode) {
                (Some((speed, goes)), _) => {
                    solver.set_equilibrium(|p| (1.0, goes(p).map(|v| v * to_lattice)));
                    format!("initialised with still air that stirs at {speed:.2} m/s, so that what rises in it does not stay alike on all sides")
                }
                (None, mode) => {
                    let from = match mode {
                        InitMode::Rest => "initialised at rest, inlet speed ramped up",
                        _ => "initialised with the free-stream velocity everywhere",
                    };
                    match o.init.disturbance.min(MOST_DISTURBANCE) {
                        d if d > 0.0 => format!("{from}, with a swirl of {} % of it round the part", (1e4 * d).round() / 100.0),
                        _ => from.into(),
                    }
                }
            },
        };
        let cell_counts = solver.cells();
        if !zones.is_empty() {
            let loads = zones.start(&solver.zone_loads());
            solver.set_disk_loads(loads);
        }
        #[cfg(feature = "gpu")]
        if gpu {
            let takes = |means| memory_of(cells, &TunnelOpts { means, ..o.clone() });
            let each = 4 * (crate::solver::means::OF_THE_FLOW + 2 * o.carries.things.len()) as u64;
            let biggest = each * solver.levels.iter().map(|lv| lv.solver.grid.n()).max().unwrap_or(0) as u64;
            let most = if means.is_some() { crate::gpu::most_in_one_buffer().map_err(SetupError::Device)? } else { u64::MAX };
            if !keeps_means_on_card(takes(means.map(|m| m.0)), takes(None), biggest, most, crate::gpu::room_for).map_err(SetupError::Device)? {
                solver.keep_means(crate::solver::Looks::default());
                means = None;
                warnings.push("the graphics card has no room for the mean of the flow over time, so the run goes without it. It has room with fewer cells".into());
            }
        }
        // the one step that needs the device: when it fails on the GPU, the same case may still work on the CPU
        let sim = Sim::with_levels(solver, gpu).map_err(|e| if gpu { SetupError::Device(e) } else { SetupError::Case(e) })?;
        let mut case = TunnelCase {
            sim,
            means,
            dims,
            size,
            length: l,
            frontal_area: area,
            re,
            dx,
            dt,
            tau,
            les,
            les_name: les_name(o),
            wall_law,
            u_lat: u,
            picture_speed: u.max(o.picture_top() / 1.6 * to_lattice) as f32,
            total_steps,
            step: 0,
            collected: 0,
            planes: Default::default(),
            cell_counts,
            adapt,
            last_regrid: 0,
            sampling: 0,
            probes: vec![],
            field_probes: vec![],
            surface_specs: vec![],
            surface_cover: vec![],
            wind: None,
            regrids: vec![],
            zones,
            carries: if re_cap.is_none() { o.carries.clone() } else { Default::default() },
            is_precursor: re_cap.is_some(),
            init_note,
            warnings,
            cells_across: o.cells,
            cuts: [1, 2].map(|a| {
                let at = picture_plane(grid.origin[a] + (dims[a] / 2) as f64 * grid.dx, [mesh_lo[a], mesh_hi[a]]);
                (((at - grid.origin[a]) / grid.dx).round() as usize).min(dims[a] - 1)
            }),
            speed: o.speed,
            rho: o.rho,
            // forces are measured on the finest level, in its lattice units
            force_scale: o.rho * dx_fine * dx_fine * (o.speed / u).powi(2),
        };
        case.run_until(Some(total_steps));
        Ok(case)
    }

    /// The criteria end the run after `end` steps at the latest. As long as it has not looked at the flow for its mean yet, that says from
    /// when on it does.
    pub fn run_until(&mut self, end: Option<usize>) {
        let Some((from, settled)) = self.means.filter(|_| self.sim.looks() == 0) else { return };
        let from = match from {
            MeansFrom::Settled => settled.min(end.map_or(usize::MAX, |end| end / 2)),
            MeansFrom::Time(t) => (t / self.dt).ceil() as usize,
        };
        self.sim.look_from(from.max(self.step + 1));
    }

    /// Cells of the coarsest level (the whole tunnel); its fields are what VTK files and
    /// checkpoints hold.
    pub fn cells(&self) -> usize {
        self.dims.iter().product()
    }

    /// Cells of all grid levels together.
    pub fn total_cells(&self) -> usize {
        self.cell_counts.0
    }

    /// Cell updates per coarse step (each level steps 2^level times): the work MLUPS counts.
    pub fn cell_updates_per_step(&self) -> usize {
        self.cell_counts.1
    }

    /// Cell size and dissipation rate of every fluid cell (finest level that holds it), in
    /// m and m²/s³, for the grid-resolution report: Δx/η with η = (ν³/ε)^¼ and ν the case's
    /// viscosity. Brings the whole field back from the GPU.
    pub fn resolution_fields(&mut self) -> crate::refine::ResolutionFields {
        let (dx, dt) = (self.dx, self.dt);
        self.sim.levels().resolution_fields(dx, dt)
    }

    /// Grid levels (1 without refinement).
    pub fn levels(&self) -> usize {
        self.sim.level_count()
    }

    /// Simulated time for the free stream to cross the tunnel once, s.
    pub fn pass_time(&self) -> f64 {
        self.dims[0] as f64 * self.dx / self.speed
    }

    /// The point the samples' moments are taken about: the middle of the part's bounding box
    /// (in the part's own frame, m).
    pub fn moment_ref(&self) -> [f64; 3] {
        self.sim.levels_cached().finest().moment_ref
    }

    pub fn report_context(&self) -> crate::case::ReportContext {
        crate::case::ReportContext::new(self.rho, self.speed, self.frontal_area, self.length)
    }

    pub fn done(&self) -> bool {
        self.step >= self.total_steps
    }

    /// Drag coefficient for a force along x, N.
    pub fn cd(&self, fx: f64) -> f64 {
        fx / (0.5 * self.rho * self.speed * self.speed * self.frontal_area)
    }

    /// Advance up to `k` steps (not past the end) and report the mean force over them.
    /// Waits for chunks submitted earlier too, and returns the last one's sample.
    pub fn advance(&mut self, k: usize) -> Sample {
        let k = k.min(self.total_steps.saturating_sub(self.step)).max(1);
        let mut parts: Vec<(usize, Sample)> = vec![];
        let mut left = k;
        while left > 0 {
            let k = left.min(self.longest_chunk());
            self.ask_zones(k);
            self.sim.submit(k);
            self.planes.push_back(Planes::default());
            self.step += k;
            left -= k;
            let mut last = None;
            while let Some((s, _, _)) = self.collect(1) {
                last = Some(s);
            }
            parts.push((k, last.expect("a collected chunk")));
        }
        Sample::joined(&parts)
    }

    /// The most steps to ask for at a time from here: any number, or up to the next look at the physics
    /// zones, whose fans and propellers follow the flow.
    pub fn longest_chunk(&self) -> usize {
        self.zones.next_look(self.step)
    }

    /// Up to `k` steps on their own, with nothing else in flight.
    pub(crate) fn run_chunk(&mut self, k: usize) -> crate::sim::Chunk {
        let k = k.min(self.longest_chunk());
        self.ask_zones(k);
        self.sim.submit(k);
        self.step += k;
        let c = self.sim.collect().expect("the chunk just submitted");
        self.collected += c.steps;
        self.zones.answered(&c.zones);
        c
    }

    /// Before the next `k` steps: the zones' fans and propellers push as they should from here on.
    fn ask_zones(&mut self, k: usize) {
        if let Some(loads) = self.zones.ask(self.step, k) {
            self.sim.set_disk_loads(loads);
        }
    }

    /// The time from which on the case asks for the mean of the flow, s. `None`: the run decides, or takes none.
    pub(crate) fn asked_means_from(&self) -> Option<f64> {
        self.means.and_then(|(from, _)| if let MeansFrom::Time(t) = from { Some(t) } else { None })
    }

    /// The time from which on the run takes the mean of the flow, s ([`TunnelOpts::means`]). `None`: it takes none.
    pub fn means_from(&self) -> Option<f64> {
        self.sim.setup().looks_at().map(|when| when.from as f64 * self.dt)
    }

    /// The physics zones in the flow, and what they have done to it.
    pub fn zones(&self) -> &crate::zones::TunnelZones {
        &self.zones
    }

    /// What the fluid carries, heat, gases and smoke, and how that is shown. Nothing in the simplified run before another.
    pub fn carries(&self) -> &crate::carried::Carries {
        &self.carries
    }

    /// Go on with the zones at the step the case is at, with their saved `state` if there is one
    /// that fits them, or else with what the flow says.
    pub(crate) fn go_on_with_zones(&mut self, state: Option<&[f64]>) {
        if !self.zones.is_empty() {
            let now = self.sim.levels().zone_loads();
            let loads = self.zones.go_on(self.step, state, &now);
            self.sim.set_disk_loads(loads);
        }
    }

    /// Take a sample every `steps` steps, at whole multiples of it, instead of one per chunk: a
    /// chunk then never goes past the end of a sample, and gives the means over the sample as far as
    /// it has come. How long the chunks are follows the speed of the computer; what they add up to
    /// does not.
    pub fn sample_every(&mut self, steps: usize) {
        self.sampling = steps;
    }

    /// Whether a sample ends at `step`.
    pub fn sample_ends(&self, step: usize) -> bool {
        self.sampling == 0 || step.is_multiple_of(self.sampling)
    }

    /// The first step from `step` on at which a sample ends.
    pub fn sample_end(&self, step: usize) -> usize {
        step.next_multiple_of(self.sampling.max(1))
    }

    /// The step at which the refinement is checked next.
    fn regrid_at(&self) -> Option<usize> {
        self.adapt.as_ref().map(|(_, every)| self.sample_end(self.last_regrid + every))
    }

    /// Whether a chunk can start now: at a step at which the refinement is checked, only once
    /// everything up to it is collected.
    pub fn ready(&self) -> bool {
        self.regrid_at().is_none_or(|at| self.step < at)
    }

    /// Start up to `k` steps without waiting, not past the end of the run or of a sample, nor
    /// [`TunnelCase::longest_chunk`]; returns how many (0 when it is not [`TunnelCase::ready`]). The
    /// result comes from [`TunnelCase::collect`], in order, with pictures of `planes` at the chunk's
    /// last step. Keeping a chunk queued while looking at the previous one keeps the GPU busy.
    pub fn submit(&mut self, k: usize, planes: Planes) -> usize {
        if !self.ready() {
            return 0;
        }
        let end = if self.sampling == 0 { self.total_steps } else { self.total_steps.min(self.sample_end(self.step + 1)) };
        let k = k.min(end.saturating_sub(self.step)).min(self.longest_chunk());
        let whole = self.sample_ends(self.step + k);
        if k > 0 {
            self.ask_zones(k);
            let probing = !self.probes.is_empty() || !self.field_probes.is_empty() || self.wind.is_some();
            // refined grids draw their pictures from all levels at collect time (CPU state)
            if (planes.any() || probing) && self.levels() == 1 {
                let mut cells = vec![];
                if planes.xy {
                    cells.extend(self.plane_xy());
                }
                if planes.xz {
                    cells.extend(self.plane_xz());
                }
                // after the planes, so the pictures find their cells where they expect them
                cells.extend(self.probe_cells().swap_remove(0));
                cells.extend(self.wind.iter().flat_map(|w| &w.cells[0]));
                self.sim.submit_picking(k, Some(&cells[..]), whole);
            } else if planes.any() || probing {
                let mut picks = self.level_plane_cells(planes);
                for (p, c) in picks.iter_mut().zip(self.probe_cells()) {
                    p.extend(c);
                }
                if let Some(w) = &self.wind {
                    picks.iter_mut().zip(&w.cells).for_each(|(p, c)| p.extend(c));
                }
                self.sim.submit_level_picks(k, picks, whole);
            } else {
                self.sim.submit_picking(k, None, whole);
            }
            self.planes.push_back(planes);
            self.step += k;
        }
        k
    }

    /// The oldest submitted chunk's sample and pictures (drawn `scale` pixels per cell),
    /// waiting for it; `None` when none is in flight.
    pub fn collect(&mut self, scale: usize) -> Option<Collected> {
        let c = self.collect_one(scale)?;
        if self.regrid_at().is_some_and(|at| self.collected >= at) && self.sim.in_flight() == 0 {
            self.last_regrid = self.collected;
            self.regrid();
        }
        Some(c)
    }

    /// Check the refinement criterion and move the boxes (dynamic refinement). An error
    /// (boxes the flow asks for that do not fit the tunnel) leaves the grid as it was.
    fn regrid(&mut self) {
        let Some((a, _)) = &self.adapt else { return };
        match self.sim.regrid(a) {
            Ok(r) if r.any() => {
                self.cell_counts = self.sim.levels_cached().cells();
                self.regrids.push((self.collected, r));
                if let Some(mut w) = self.wind.take() {
                    (w.in_flow, w.cells) = self.wind_cells(w.mean.points());
                    self.wind = Some(w);
                }
            }
            Ok(_) => {}
            Err(e) => eprintln!("   refinement left as it was: {e}"),
        }
    }

    /// Dynamic refinement settings, when the boxes follow the flow.
    pub fn adapt(&self) -> Option<&crate::refine::Adapt> {
        self.adapt.as_ref().map(|(a, _)| a)
    }

    fn collect_one(&mut self, scale: usize) -> Option<Collected> {
        let c = self.sim.collect()?;
        let planes = self.planes.pop_front().unwrap_or_default();
        self.collected += c.steps;
        self.zones.answered(&c.zones);
        let f = c.force.map(|v| v / c.over.max(1) as f64 * self.force_scale);
        // lever arms are in finest cells
        let m = about_origin(self.moment_ref(), f, c.torque.map(|v| v / c.over.max(1) as f64 * self.force_scale * self.sim.levels_cached().finest_dx()));
        let probes = self.probe_values();
        self.sum_wind(c.steps);
        let loads = self.surface_values(&c);
        let mut pics = Pictures::default();
        if let Some((cells, pops)) = &c.picked {
            let [nx, ny, nz] = self.dims;
            let q = self.sim.setup().lat.q;
            let u = self.picture_speed;
            let mut at = 0;
            if planes.xy {
                let n = nx * ny;
                pics.xy = Some(output::speed_picked(self.sim.setup(), nx, ny, &cells[at..at + n], &pops[at * q..(at + n) * q], u, scale));
                at += n;
            }
            if planes.xz {
                let n = nx * nz;
                pics.xz = Some(output::speed_picked(self.sim.setup(), nx, nz, &cells[at..at + n], &pops[at * q..(at + n) * q], u, scale));
            }
        }
        if self.levels() > 1 {
            if planes.xy {
                pics.xy = Some(self.composite(false, scale, false));
            }
            if planes.xz {
                pics.xz = Some(self.composite(true, scale, false));
            }
        }
        let u = self.u_lat;
        let res = c.residual.map(|r| {
            [("continuity", r.rho / u), ("x-momentum", r.u[0] / u), ("y-momentum", r.u[1] / u), ("z-momentum", r.u[2] / u)]
                .into_iter()
                .map(|(f, v)| fluidcraft_case::Residual { field: f.into(), value: v })
                .collect()
        });
        Some((Sample { step: self.collected, time: self.collected as f64 * self.dt, force: f, moment: m, cd: self.cd(f[0]), probes, loads, courant: [f64::NAN; 2], surface_stats: self.field_values() }, pics, res))
    }

    /// The reports on named surfaces for a collected chunk: the rows each takes in, summed and scaled like
    /// the force on the whole part, with the moment taken about the origin.
    fn surface_values(&self, c: &crate::sim::Chunk) -> [(u64, f64); crate::case::MAX_SURFACE_REPORTS] {
        if self.surface_specs.is_empty() || c.surf.is_empty() {
            return Default::default();
        }
        let k = self.force_scale / c.over.max(1) as f64;
        let (dxf, mr) = (self.sim.levels_cached().finest_dx(), self.moment_ref());
        let vals: Vec<f64> = self
            .surface_specs
            .iter()
            .zip(&self.surface_cover)
            .map(|(spec, cover)| {
                if cover.is_empty() {
                    return f64::NAN;
                }
                let mut v = [0.0; 6];
                for r in cover.iter().filter_map(|&g| c.surf.get(g as usize)) {
                    for a in 0..6 {
                        v[a] += r[a];
                    }
                }
                let f = [v[0] * k, v[1] * k, v[2] * k];
                // lever arms are in finest cells
                spec.of_total(f, about_origin(mr, f, [v[3] * k * dxf, v[4] * k * dxf, v[5] * k * dxf]))
            })
            .collect();
        Sample::load_slots(&self.surface_specs, &vals)
    }

    /// Continue counting from `step` (restart from a saved state; nothing may be in flight).
    pub fn set_step(&mut self, step: usize) {
        self.step = step;
        self.collected = step;
        self.last_regrid = step;
    }

    /// Chunks submitted and not yet collected.
    pub fn in_flight(&self) -> usize {
        self.sim.in_flight()
    }

    /// Steps whose results have been collected.
    pub fn collected_steps(&self) -> usize {
        self.collected
    }

    /// Cells of the plane across Z, row by row from the bottom.
    fn plane_xy(&self) -> Vec<u32> {
        let [nx, ny, _] = self.dims;
        let k = self.cuts[1];
        (0..nx * ny).map(|c| (c + nx * ny * k) as u32).collect()
    }

    /// Cells of the plane across Y, row by row from the bottom.
    fn plane_xz(&self) -> Vec<u32> {
        let [nx, ny, nz] = self.dims;
        let j = self.cuts[0];
        (0..nx * nz).map(|c| ((c % nx) + nx * (j + ny * (c / nx))) as u32).collect()
    }

    /// Per level, the cells nearest the picture planes (what [`TunnelCase::composite`] reads).
    /// Read `probes` at the end of every chunk from now on (at most [`crate::case::MAX_PROBES`]).
    pub fn set_probes(&mut self, probes: Vec<crate::case::ProbeSpec>) {
        self.probes = probes;
        self.probes.truncate(crate::case::MAX_PROBES);
    }

    /// Read `probes` too at the end of every chunk from now on, as many as they are: the velocity, the pressure, what the fluid
    /// carries, and all that in the mean over time. Of a field that the run does not have there is no value.
    pub fn set_field_probes(&mut self, probes: Vec<FieldProbe>) {
        let reads = |p: &FieldProbe| {
            let flow = crate::case::ProbeQuantity::ALL.into_iter().find(|q| q.as_field() == p.field).map(Reads::Flow);
            let over_time = || OverTime::ALL.into_iter().find(|f| f.name().0 == p.field.name).map(|f| Reads::OverTime(f, p.field.component));
            let carried_over_time = || self.carries.over_time().into_iter().find(|f| f.1 == p.field.name).map(|f| Reads::CarriedOverTime(f.0));
            flow.or_else(|| self.carries.field(&p.field.name).map(Reads::Carried)).or_else(over_time).or_else(carried_over_time)
        };
        self.field_probes = probes.iter().filter_map(|p| Some((p.key, p.at, reads(p)?))).collect();
        self.sim.tell_means(self.field_probes.iter().any(|p| matches!(p.2, Reads::OverTime(..) | Reads::CarriedOverTime(_))));
    }

    /// Fill [`Sample::loads`] with the reports on named surfaces `specs` from now on (at most
    /// [`crate::case::MAX_SURFACE_REPORTS`]). Needs a part whose triangles name their surfaces, as
    /// [`read_surface`] gives them when the run starts: without, the values stay NaN. A report that no
    /// surface of the part matches is NaN too.
    pub fn set_surface_reports(&mut self, mut specs: Vec<crate::case::SurfaceLoadSpec>) {
        specs.truncate(crate::case::MAX_SURFACE_REPORTS);
        // the rows follow the obstacles' surfaces, which a regrid does not change
        let names = self.surface_names();
        self.surface_cover = specs.iter().map(|s| names.iter().enumerate().filter(|(_, n)| s.covers(n)).map(|(i, _)| i as u32).collect()).collect();
        self.surface_specs = specs;
    }

    /// The surfaces the lattice gives loads on: those of the part, as `<part>/<surface>`. Empty when the
    /// part was made without named surfaces.
    pub fn surface_names(&self) -> &[String] {
        self.sim.levels_cached().finest().surface_names()
    }

    /// How many of the wall links could be placed on no named surface (their force is in the force on the
    /// whole part and in no surface's), and how many wall links there are.
    pub fn unassigned_links(&self) -> (usize, usize) {
        let s = self.sim.levels_cached().finest();
        (s.unassigned_links(), s.surface_links().len())
    }

    /// Per level, the cells the probes interpolate from (the eight around each point).
    fn probe_cells(&self) -> Vec<Vec<u32>> {
        let r = self.sim.levels_cached();
        let at = || self.probes.iter().map(|s| s.at).chain(self.field_probes.iter().map(|p| p.1));
        r.levels.iter().map(|lv| at().flat_map(|p| lv.solver.cells_around(p)).map(|c| c as u32).collect()).collect()
    }

    /// Measure the mean wind at `points` (m, in the axes of the parts) from now on: how fast the air goes there,
    /// whatever way, at the end of every chunk from [`TunnelCase::submit`]. [`TunnelCase::mean_wind`] gives it.
    pub fn measure_wind(&mut self, points: Arc<Vec<[f64; 3]>>) {
        let (in_flow, cells) = self.wind_cells(&points);
        self.wind = Some(WindPoints { mean: MeanWind::new(points), in_flow, cells });
    }

    /// The mean wind at the points of [`TunnelCase::measure_wind`] over the last `share` of the run so far.
    pub fn mean_wind(&self, share: f64) -> Option<WindMean> {
        self.wind.as_ref()?.mean.over_last(share)
    }

    /// Which of `points` are in the flow, and per level the cells those it holds are read from, each once.
    fn wind_cells(&self, points: &[[f64; 3]]) -> (Vec<bool>, Vec<Vec<u32>>) {
        let r = self.sim.levels_cached();
        let mut cells = vec![vec![]; r.levels.len()];
        let in_flow = points
            .iter()
            .map(|p| {
                let l = r.level_read_at(*p);
                let s = &r.levels[l].solver;
                let (g, d) = (s.grid, s.grid.dims());
                let near = [0, 1, 2].map(|a| ((p[a] - g.origin[a]) / g.dx).round());
                let held = (0..3).all(|a| near[a] >= 0.0 && near[a] < d[a] as f64) && !crate::solver::is_solid(s.flags[g.idx(near[0] as usize, near[1] as usize, near[2] as usize)]);
                if held {
                    cells[l].extend(s.cells_around(*p).map(|c| c as u32));
                }
                held
            })
            .collect();
        for c in &mut cells {
            c.sort_unstable();
            c.dedup();
        }
        (in_flow, cells)
    }

    /// Add the wind at the points it is measured at, from the populations the last chunk of `steps` brought back.
    fn sum_wind(&mut self, steps: usize) {
        let Some(w) = self.wind.as_mut() else { return };
        let r = self.sim.levels_cached();
        let to_speed = self.speed / self.u_lat;
        let speeds: Vec<f64> = w
            .mean
            .points()
            .par_iter()
            .zip(&w.in_flow)
            .map(|(p, held)| {
                let u = r.sample_moments(*p).1;
                if *held { crate::geometry::dot(u, u).sqrt() * to_speed } else { f64::NAN }
            })
            .collect();
        w.mean.add(steps as f64, speeds.into_iter());
    }

    /// The velocity or the pressure at the point `at` (physical units), from the populations the last chunk brought back.
    fn flow_at(&self, quantity: crate::case::ProbeQuantity, at: [f64; 3]) -> f64 {
        let (rho, u) = self.sim.levels_cached().sample_moments(at);
        let us = self.speed / self.u_lat;
        quantity.of(u.map(|v| v * us), (rho - 1.0) / 3.0 * self.rho * us * us)
    }

    /// The values of the probes, from the last chunk.
    fn probe_values(&self) -> [(u64, f64); crate::case::MAX_PROBES] {
        let values: Vec<f64> = self.probes.iter().map(|s| self.flow_at(s.quantity, s.at)).collect();
        Sample::probe_slots(&self.probes, &values)
    }

    /// The values of the fields that are read at points, by their keys, from the last chunk.
    fn field_values(&self) -> Vec<(u64, f64)> {
        let (levels, things) = (self.sim.levels_cached(), self.carries.things.len());
        let value = |&(_, at, reads): &(u64, [f64; 3], Reads)| {
            let finest = &levels.levels[levels.level_read_at(at)].solver;
            match reads {
                Reads::Flow(q) => self.flow_at(q, at),
                Reads::Carried(shown) => self.carries.value(shown, &(0..things).map(|k| finest.sample_amount(k, at)).collect::<Vec<_>>()),
                Reads::OverTime(field, part) => finest.sample_mean(field, at, self.speed / self.u_lat, self.rho).map_or(f64::NAN, |v| match part.vector_index() {
                    Some(axis) => v[axis],
                    None if field.is_vector() => crate::geometry::dot(v, v).sqrt(),
                    None => v[0],
                }),
                Reads::CarriedOverTime(shown) => {
                    let has = |k: usize| finest.sample_mean_amount(k, at).unwrap_or(f64::NAN);
                    self.carries.value(shown, &(0..things).map(has).collect::<Vec<_>>())
                }
            }
        };
        self.field_probes.iter().map(|p| (p.0, value(p))).collect()
    }

    fn level_plane_cells(&self, planes: Planes) -> Vec<Vec<u32>> {
        let r = self.sim.levels_cached();
        let g0 = r.levels[0].solver.grid;
        let [j, k] = self.cuts;
        let (ymid, zmid) = (g0.center(0, j, 0)[1], g0.center(0, 0, k)[2]);
        r.levels
            .iter()
            .map(|lv| {
                let g = lv.solver.grid;
                let d = g.dims();
                let near = |x: f64, a: usize| {
                    let k = ((x - g.origin[a]) / g.dx).round();
                    (k >= 0.0 && (k as usize) < d[a]).then_some(k as usize)
                };
                let mut cells = vec![];
                if let (true, Some(k)) = (planes.xy, near(zmid, 2)) {
                    cells.extend((0..d[0] * d[1]).map(|c| (c + d[0] * d[1] * k) as u32));
                }
                if let (true, Some(j)) = (planes.xz, near(ymid, 1)) {
                    cells.extend((0..d[0] * d[2]).map(|c| ((c % d[0]) + d[0] * (j + d[1] * (c / d[0]))) as u32));
                }
                cells
            })
            .collect()
    }

    /// Speed on the plane across Z (`xz` false) or across Y, drawn from the finest
    /// level at each point, at up to the finest spacing (at most 2048 pixels wide before
    /// `scale`).
    fn composite(&mut self, xz: bool, scale: usize, sync: bool) -> output::Image {
        let ([nx, ny, nz], [j, k]) = (self.dims, self.cuts);
        let u = self.picture_speed;
        let r = if sync { self.sim.levels() } else { self.sim.levels_cached() };
        let g = r.levels[0].solver.grid;
        let f = (1usize << (r.levels.len() - 1)).min((2048 / nx).max(1));
        let d = g.dx / f as f64;
        let (h, mid) = if xz { (nz, g.center(0, j, 0)[1]) } else { (ny, g.center(0, 0, k)[2]) };
        let at = |i: usize, a: usize| g.origin[a] - 0.5 * g.dx + (i as f64 + 0.5) * d;
        output::Image::from_field(
            nx * f,
            h * f,
            |x, y| {
                let p = if xz { [at(x, 0), mid, at(y, 2)] } else { [at(x, 0), at(y, 1), mid] };
                r.speed_at(p).map(|v| v / (1.6 * u))
            },
            output::sequential,
            (scale / f).max(1),
        )
    }

    /// Velocity magnitude on the plane across Z (x horizontal, y vertical), as RGB.
    /// Reads back only that plane.
    pub fn speed_slice_xy(&mut self, scale: usize) -> output::Image {
        if self.levels() > 1 {
            return self.composite(false, scale, true);
        }
        let (u, k) = (self.picture_speed, self.cuts[1]);
        let cells: Vec<usize> = self.plane_xy().into_iter().map(|c| c as usize).collect();
        output::speed_xy(self.sim.state_of(&cells), k, u, scale)
    }

    /// Velocity magnitude on the plane across Y (x horizontal, z vertical), as RGB.
    /// Reads back only that plane.
    pub fn speed_slice_xz(&mut self, scale: usize) -> output::Image {
        if self.levels() > 1 {
            return self.composite(true, scale, true);
        }
        let (u, j) = (self.picture_speed, self.cuts[0]);
        let cells: Vec<usize> = self.plane_xz().into_iter().map(|c| c as usize).collect();
        output::speed_xz(self.sim.state_of(&cells), j, u, false, scale)
    }

    pub fn summary(&self) -> String {
        format!(
            "{}: {}\npart: {:.4} × {:.4} × {:.4} m, Re = {:.0} (based on {:.4} m)\ngrid: {} × {} × {} = {:.2} M cells, dx = {:.3e} m, tau = {:.5}{}",
            if self.is_precursor { "initialisation" } else { "case" },
            self.init_note,
            self.size[0],
            self.size[1],
            self.size[2],
            self.re,
            self.length,
            self.dims[0],
            self.dims[1],
            self.dims[2],
            self.cells() as f64 / 1e6,
            self.dx,
            self.tau,
            if self.les {
                let law = if self.wall_law { " with the law of the wall" } else { "" };
                format!("  → under-resolved, {}{law} switched on (results are indicative only)", self.les_name)
            } else {
                String::new()
            },
        ) + &self.refinement_note()
    }

    /// The levels line of the summary, empty without refinement.
    fn refinement_note(&self) -> String {
        let l = self.levels();
        if l == 1 {
            return String::new();
        }
        let uniform = self.cells() as f64 * 8f64.powi(l as i32 - 1);
        format!(
            "\nrefinement: {} levels, finest dx = {:.3e} m ({} cells across the part), {:.2} M cells in all ({:.0} times fewer than one uniform fine grid)",
            l,
            self.dx / (1u64 << (l - 1)) as f64,
            self.cells_across,
            self.total_cells() as f64 / 1e6,
            uniform / self.total_cells() as f64
        ) + &match self.adapt() {
            Some(a) => format!(
                "\n  boxes follow the flow: {} above {}{}",
                match a.criterion {
                    crate::refine::Criterion::Vorticity => "|ω|Δx/U",
                    crate::refine::Criterion::VelocityGradient => "|∇u|Δx/U",
                },
                a.threshold,
                if self.regrids.is_empty() { String::new() } else { format!(", moved {} times", self.regrids.len()) }
            ),
            None => String::new(),
        }
    }

    /// One line per regrid that changed the grid since `from` (index into
    /// [`TunnelCase::regrids`]), for the output window.
    pub fn regrid_lines(&self, from: usize) -> Vec<String> {
        self.regrids
            .iter()
            .skip(from)
            .map(|(step, r)| {
                let lv: Vec<String> = r.changed.iter().enumerate().filter(|(_, &c)| c).map(|(l, _)| (l + 1).to_string()).collect();
                format!(
                    "step {step}: refinement boxes moved (level {}), {:.2} → {:.2} M cells{}",
                    lv.join(", "),
                    r.cells_before as f64 / 1e6,
                    r.cells_after as f64 / 1e6,
                    if r.threshold > self.adapt().map_or(0.0, |a| a.threshold) * 1.0001 { format!(", threshold raised to {:.3} by the cell limit", r.threshold) } else { String::new() }
                )
            })
            .collect()
    }
}

/// The part's triangles in the units `o.scale` converts to metres: the case's parts when it
/// has any (made again from their sources: a parametric part is rebuilt by SolidCraft), else
/// its STL file.
pub fn read_part(o: &TunnelOpts) -> Result<Vec<[crate::geometry::V3; 3]>, String> {
    read_part_whole(o).map(|s| s.tris)
}

/// As [`read_part`], with which triangles belong together ([`crate::parts::Surface::parts`] and
/// `solids`) and no groups: what a mesh of the part is made from.
pub fn read_part_whole(o: &TunnelOpts) -> Result<crate::parts::Surface, String> {
    use crate::parts::Surface;
    if !o.parts.is_empty() {
        let s = crate::parts::surface(&o.parts, Path::new("."))?;
        let k = 1.0 / o.scale;
        return Ok(Surface { tris: s.tris.into_iter().map(|t| t.map(|v| v.map(|c| c * k))).collect(), solids: s.solids, parts: s.parts, ..Default::default() });
    }
    let tris = stl::read_stl(&o.stl).map_err(|e| format!("{}: {e}", o.stl.display()))?;
    if tris.is_empty() {
        return Err(format!("{}: no triangles", o.stl.display()));
    }
    Ok(Surface { tris, ..Default::default() })
}

/// As [`read_part`], with the triangles in groups, one per named surface: what a run needs to give forces per
/// surface. A case's parts give the groups of [`crate::parts::surface`]. An STL file in several named solids
/// gives `<part>/<solid>` when its solids are the surfaces `plain` (the setup's first part: its name and
/// surfaces) says, the surfaces the finite-volume solver names them; any other STL file is one group,
/// `<part>/<first surface>`, or `Part/surface` without `plain`. The triangles are in the order [`read_part`]
/// gives them, and a parametric part is made once.
pub fn read_surface(o: &TunnelOpts, plain: Option<(&str, &[String])>) -> Result<crate::parts::Surface, String> {
    use crate::parts::Surface;
    if !o.parts.is_empty() {
        let mut s = crate::parts::surface(&o.parts, Path::new("."))?;
        let k = 1.0 / o.scale;
        for t in &mut s.tris {
            *t = t.map(|v| v.map(|c| c * k));
        }
        return Ok(s);
    }
    let tris = read_part(o)?;
    let (part, surfaces): (&str, &[String]) = plain.unwrap_or(("Part", &[]));
    let one = |tris: Vec<[crate::geometry::V3; 3]>| Surface {
        tri_group: vec![0; tris.len()],
        groups: vec![format!("{part}/{}", surfaces.first().map_or("surface", |s| s.as_str()))],
        tris,
        ..Default::default()
    };
    if surfaces.len() < 2 {
        return Ok(one(tris));
    }
    let Ok(solids) = stl::read_stl_solids(&o.stl) else { return Ok(one(tris)) };
    let (mut names, mut tri_group): (Vec<String>, Vec<u32>) = (vec![], Vec::with_capacity(tris.len()));
    for (name, t) in &solids {
        let name = crate::model::face_name(name);
        let g = match names.iter().position(|n| *n == name) {
            Some(g) => g,
            None => {
                names.push(name);
                names.len() - 1
            }
        };
        tri_group.extend(std::iter::repeat_n(g as u32, t.len()));
    }
    let same = tri_group.len() == tris.len() && names.len() == surfaces.len() && names.iter().all(|n| !n.is_empty() && surfaces.contains(n));
    if !same {
        return Ok(one(tris));
    }
    Ok(Surface { tris, tri_group, groups: names.into_iter().map(|n| format!("{part}/{n}")).collect(), ..Default::default() })
}

/// The part of the run `o`: by its surfaces ([`read_surface`]) where reports give forces on them (`loads`), some of them move or
/// are rough, or something comes out of them or goes through, and else as one piece ([`read_part_whole`]).
pub fn read_for_run(o: &TunnelOpts, loads: bool, plain: Option<(&str, &[String])>) -> Result<crate::parts::Surface, String> {
    if loads || !o.moving.is_empty() || !o.rough.is_empty() || o.carries.by_surface() {
        read_surface(o, plain)
    } else {
        read_part_whole(o)
    }
}

pub fn collision_name(c: Collision) -> &'static str {
    match c {
        Collision::Trt => "TRT (D3Q19)",
        Collision::Cumulant => "cumulant (D3Q27)",
    }
}

/// What a finished command-line run gives: means over the last quarter of the run.
#[derive(Clone, Debug, PartialEq)]
pub struct RunSummary {
    pub stopped: String,
    /// Force on the part, N.
    pub force: [f64; 3],
    pub cd: f64,
    /// Each report's name, value and unit.
    pub reports: Vec<(String, f64, String)>,
}

/// What is said of a lattice run that has blown up.
pub const DIVERGED: &str = "the flow diverged (forces are not finite): the lattice is too coarse for this speed and viscosity. Use a finer Fidelity level, lower the speed, or switch to the finite-volume solver";

impl Sample {
    /// Whether the run has blown up: a lattice that cannot carry its flow ends in forces that are
    /// no numbers, and such a run has not finished but failed.
    pub fn diverged(&self) -> bool {
        !self.force.iter().chain(&self.moment).all(|v| v.is_finite())
    }
}

/// What a lattice Boltzmann run of `c` leaves out that its settings ask for: the density
/// changes and shock waves of a fast gas flow, and radiation. Studio and agents
/// hear it from the advisor; this is for the command line.
fn lattice_limits(c: &crate::case::Case) -> Vec<String> {
    use fluidcraft_case::regime::{gas_mach, INCOMPRESSIBLE_BELOW_MACH};
    let mut v = vec![];
    if let Some(m) = gas_mach(c.tunnel.speed, c.tunnel.rho).filter(|m| *m >= INCOMPRESSIBLE_BELOW_MACH) {
        v.push(format!(
            "the flow is at Mach {m:.2} (the fluid taken as air at 15 °C): the lattice runs at Mach {:.2} whatever the speed, so the result is the incompressible flow, without its density changes or shock waves",
            U_LAT * 3f64.sqrt()
        ));
    }
    for p in c.setup.physics.iter().filter(|p| p.energy.as_ref().is_some_and(|e| e.radiation.is_some())) {
        v.push(format!("physics \"{}\" has radiation, which the lattice Boltzmann method ignores: it carries heat with the air and through it only", p.name));
    }
    v
}

/// Run a tunnel case from the command line until its stopping criteria are met, and write
/// forces and reports (CSV), slices (PNG) and the flow field (VTK) to its output folder.
pub fn run(c: &crate::case::Case) -> io::Result<RunSummary> {
    run_from(c, None)
}

/// The command line runs lattice Boltzmann cases only: a case whose solver is a finite-volume one
/// is refused with the way to run it, before any work (here and in a study, which runs each point
/// through [`run_from`]).
pub fn require_lattice(c: &crate::case::Case) -> io::Result<()> {
    if !c.solver.method.is_fv() {
        return Ok(());
    }
    Err(io::Error::other(format!(
        "the case's solver is \"{}\", and the command line runs lattice Boltzmann cases only: open the case in FluidCraft Studio, \
         or run it headless with the MCP server (fluidcraft-mcp --headless: case_open, then run_start), \
         or switch its solver to lattice Boltzmann in Studio or with the MCP server's solver.set (both also pick a lattice mesh; changing only the method in the case file leaves a mesh that does not suit it)",
        c.solver.method.describe()
    )))
}

/// Set a run up with `attempt(gpu)`: on the GPU when `want_gpu`, and when the GPU cannot be used for it
/// ([`SetupError::Device`]) and was not forced (`--gpu`), after `on_fallback` has been told why, on the CPU
/// instead. `attempt` does all of the set-up that touches the device, a simplified run first and the case it
/// starts included, so the whole set-up moves to the CPU together and the two never run on different
/// devices. A forced GPU keeps its error, and so does any other failure: the CPU would meet it too.
fn with_cpu_fallback<T>(want_gpu: bool, forced: bool, mut attempt: impl FnMut(bool) -> Result<T, SetupError>, on_fallback: impl FnOnce(&str)) -> Result<T, String> {
    match attempt(want_gpu) {
        Err(SetupError::Device(why)) if want_gpu && !forced => {
            on_fallback(&why);
            attempt(false).map_err(String::from)
        }
        r => r.map_err(String::from),
    }
}

/// [`run`], saving restart files to `<out>/restart` as the case's autosave setting says (and at
/// the end), and with `resume` ("latest" or a file) continuing from one instead of starting
/// afresh; `forces.csv` then keeps its lines up to the restart and continues.
pub fn run_from(c: &crate::case::Case, resume: Option<&str>) -> io::Result<RunSummary> {
    use crate::case::{should_stop, step_limit, Progress};
    use fluidcraft_case::restart::{self, Autosave, RestartDir};
    require_lattice(c)?;
    for i in c.check() {
        if i.error {
            return Err(io::Error::other(i.message));
        }
        eprintln!("warning: {}", i.message);
    }
    for w in lattice_limits(c) {
        eprintln!("warning: {w}");
    }
    let c = &*c.in_lab();
    let o = &c.tunnel_opts();
    fs::create_dir_all(&o.out)?;
    // --gpu forces the GPU, and a GPU that cannot be used is then an error; a case saved with "run on GPU" uses
    // it when this build has one, and goes on on the CPU, with a warning, when it cannot be used
    let forced = crate::sim::USE_GPU.load(std::sync::atomic::Ordering::Relaxed);
    let want_gpu = forced || crate::preflight::try_card(c.gpu() && cfg!(feature = "gpu"));
    let specs = crate::case::surface_load_specs(&c.reports);
    let plain = c.plain_part();
    let part = read_for_run(o, !specs.is_empty(), plain.as_ref().map(|(n, s)| (n.as_str(), &s[..]))).map_err(io::Error::other)?;
    let restarts = RestartDir::new(o.out.join("restart"), c.solver.autosave().keep);
    let resumed = match resume {
        Some(asked) => Some(restart::resolve(asked, &restarts.dir).map_err(io::Error::other)?),
        None => None,
    };
    // the simplified run first, if the case has one, and the full case it starts, on one device: when the GPU fails
    // at either, both are made again on the CPU
    let resuming = resumed.is_some();
    let precursor_on_gpu = std::cell::Cell::new(false);
    let setup = |gpu: bool| -> Result<TunnelCase, SetupError> {
        let precursor = if resuming { None } else { TunnelCase::precursor_setup(part.clone().mesh(), o, gpu)? };
        match precursor {
            Some(mut pre) => {
                println!("{}", pre.summary());
                let t0 = Instant::now();
                let report = (pre.total_steps / 10).max(1);
                while !pre.done() {
                    let s = pre.advance(report);
                    eprintln!("  init {:>5.1} %  C_D = {:.4}", 100.0 * s.step as f64 / pre.total_steps as f64, s.cd);
                }
                println!("initialisation took {:.1} s", t0.elapsed().as_secs_f64());
                precursor_on_gpu.set(gpu);
                TunnelCase::build(part.clone().mesh(), o, gpu, None, Some(pre))
            }
            None => TunnelCase::build(part.clone().mesh(), o, gpu, None, None),
        }
    };
    let mut case = with_cpu_fallback(want_gpu, forced, setup, |why| {
        let again = if precursor_on_gpu.get() { " (the simplified initialisation run is repeated there, so that both run on the same device)" } else { "" };
        eprintln!("warning: the GPU could not be used ({why}); running on the CPU{again}");
    })
    .map_err(io::Error::other)?;
    // the case holds the part now, and the triangles are not needed again
    let named = !part.groups.is_empty();
    drop(part);
    case.set_surface_reports(specs);
    for w in &case.warnings {
        eprintln!("warning: {w}");
    }
    if named {
        for n in crate::case::surface_load_notes(&c.reports, Some(case.surface_names())) {
            eprintln!("warning: {n}");
        }
        let (u, n) = case.unassigned_links();
        if u > 0 {
            eprintln!("warning: {u} of {n} wall links could not be placed on a named surface: their force is in the force on the whole part and in no surface's");
        }
    }
    // forces.csv lines of the run before the restart
    let mut earlier = String::new();
    if let Some((info, mut r)) = resumed {
        if r.str("run/solver").as_deref() != Ok("lbm") {
            return Err(io::Error::other(format!("{}: not a restart file of a lattice Boltzmann run", info.path.display())));
        }
        r.scope("flow", |r| crate::lbm::read_state(&mut case, r)).map_err(|e| io::Error::other(format!("{}: {e}", info.path.display())))?;
        println!("continued from {} at step {} (t = {:.4} s)", info.path.display(), info.step, info.time);
        if let Ok(old) = fs::read_to_string(o.out.join("forces.csv")) {
            for line in old.lines().skip(1) {
                match line.split(',').next().and_then(|x| x.parse::<usize>().ok()) {
                    Some(st) if st <= info.step as usize => {
                        earlier.push_str(line);
                        earlier.push('\n');
                    }
                    _ => break,
                }
            }
        }
    } else if let Some(f) = restarts.list().last() {
        println!("note: {} holds restart files of an earlier run (newest: step {}); add --resume to continue it", restarts.dir.display(), f.step);
    }
    let mut autosave = Autosave::new(c.solver.autosave(), case.step as u64);
    let save = |case: &mut TunnelCase| {
        if !crate::lbm::restartable(case) {
            return;
        }
        let mut w = restart::writer(case.step as u64, case.step as f64 * case.dt);
        w.str("run/solver", "lbm");
        w.scope("flow", |w| crate::lbm::write_state_into(case, w));
        if let Err(e) = restarts.save(case.step as u64, w) {
            eprintln!("  could not save the restart file: {e}");
        }
    };
    if autosave.settings.enabled() {
        println!("restart files: {} in {}", autosave.settings.describe(), restarts.dir.display());
        if !crate::lbm::restartable(&case) {
            println!("  (not for refined lattices yet: this run cannot be continued after a crash)");
        }
    }
    let (dt, pass) = (case.dt, case.pass_time());
    let ctx = case.report_context();
    let end = step_limit(&c.stopping, dt, pass);
    case.run_until(end);
    case.total_steps = end.unwrap_or(usize::MAX / 2);
    println!("{}", case.summary());
    if case.sim.is_gpu() {
        eprintln!("   running on {}", case.sim.device_name());
    }
    let total = case.total_steps;
    let bounded = total < usize::MAX / 2;
    if bounded {
        println!(
            "frontal area {:.4e} m², running up to {} steps",
            case.frontal_area, total
        );
    } else {
        println!(
            "frontal area {:.4e} m², running until the stopping criteria are met",
            case.frontal_area
        );
    }

    // forces are averaged over each reporting interval
    let mut csv = String::from("step,time_s,Fx_N,Fy_N,Fz_N,C_D");
    for r in c.reports.iter() {
        csv += &format!(",{}", r.name.replace(',', " "));
    }
    csv.push('\n');
    csv.push_str(&earlier);
    let t0 = Instant::now();
    let step0 = case.step;
    let chunk = if bounded {
        total / 40
    } else {
        (pass / dt) as usize / 40
    }
    .max(1);
    let mut samples: Vec<Sample> = vec![];
    // expression reports with the parameters' values
    let bound = c.reports_with_parameters();
    let reason = loop {
        if case.done() {
            break "step limit".to_string();
        }
        let s = case.advance(chunk);
        samples.push(s.clone());
        let f = s.force;
        csv += &format!(
            "{},{:.6e},{:.6e},{:.6e},{:.6e},{:.5}",
            s.step, s.time, f[0], f[1], f[2], s.cd
        );
        // statistics and running averages take their values from every sample so far
        let series = c.reports.iter().any(|r| r.needs_history()).then(|| crate::reports::Series::new(&bound, &samples, &ctx));
        for r in c.reports.iter() {
            let v = match &series {
                // (by name: `bound` also has one for each surface of a report split by surface)
                Some(se) if r.needs_history() => se.of(&r.name).and_then(|v| v.last().copied()).unwrap_or(f64::NAN),
                _ => r.value(&s, &ctx),
            };
            csv += &format!(",{v:.6e}");
        }
        csv.push('\n');
        if s.diverged() {
            // the forces up to here are what there is to look at
            fs::write(o.out.join("forces.csv"), &csv)?;
            return Err(io::Error::other(format!("{DIVERGED} (step {})", s.step)));
        }
        let el = t0.elapsed().as_secs_f64();
        if bounded {
            eprintln!(
                "  {:>5.1} %  C_D = {:.4}  ({:.1} MLUPS, {:.0} s left)",
                100.0 * s.step as f64 / total as f64,
                s.cd,
                case.cell_updates_per_step() as f64 * (s.step - step0) as f64 / el / 1e6,
                el / (s.step - step0).max(1) as f64 * total.saturating_sub(s.step) as f64
            );
        } else {
            eprintln!(
                "  step {}  t = {:.4e} s  C_D = {:.4}  ({:.1} MLUPS)",
                s.step,
                s.time,
                s.cd,
                case.cell_updates_per_step() as f64 * (s.step - step0) as f64 / el / 1e6
            );
        }
        if autosave.due(case.step as u64) {
            fs::write(o.out.join("forces.csv"), &csv)?;
            save(&mut case);
            autosave.saved(case.step as u64);
        }
        let p = Progress {
            step: case.step,
            time: s.time,
            wall: el,
            dt,
            dt_varies: false,
            pass_time: pass,
            samples: &samples,
            reports: &c.reports,
            ctx,
            residuals: &[],
        };
        if let Some(r) = should_stop(&c.stopping, &p) {
            break r;
        }
    };
    println!("stopped: {reason}");
    if autosave.settings.enabled() {
        save(&mut case);
    }
    let q = &samples[samples.len() * 3 / 4..];
    let mean = |v: &dyn Fn(&Sample) -> f64| q.iter().map(v).sum::<f64>() / q.len().max(1) as f64;
    let fm = [0, 1, 2].map(|a| mean(&|s: &Sample| s.force[a]));
    println!(
        "mean over last quarter: drag {:.4e} N, side {:.4e} N, lift {:.4e} N, C_D = {:.4}",
        fm[0],
        fm[1],
        fm[2],
        case.cd(fm[0])
    );
    for l in case.zones().lines().into_iter().chain(case.zones().warnings()) {
        println!("{l}");
    }
    let mut reports = vec![];
    let series = crate::reports::Series::new(&bound, &samples, &ctx);
    for r in c.reports.iter() {
        let u = if r.unit().is_empty() {
            String::new()
        } else {
            format!(" {}", r.unit())
        };
        let Some(all) = series.of(&r.name) else { continue };
        let last = &all[samples.len() * 3 / 4..];
        let v = last.iter().sum::<f64>() / last.len().max(1) as f64;
        println!("  {}: {:.5e}{u}", r.name, v);
        reports.push((r.name.clone(), v, r.unit().to_string()));
    }
    fs::write(o.out.join("forces.csv"), csv)?;
    let sc = (900 / case.dims[0]).max(1);
    case.speed_slice_xy(sc).save_png(&o.out.join("speed_xy.png"))?;
    case.speed_slice_xz(sc).save_png(&o.out.join("speed_xz.png"))?;
    let us = o.speed / case.u_lat;
    output::write_vtk(case.sim.state(), &o.out.join("flow.vtk"), us)?;
    println!("wrote forces.csv, speed_xy.png, speed_xz.png, flow.vtk to {}", o.out.display());
    Ok(RunSummary { stopped: reason, force: fm, cd: case.cd(fm[0]), reports })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_command_line_says_what_the_lattice_leaves_out() {
        let mut c = crate::case::Case::default();
        assert!(lattice_limits(&c).is_empty(), "10 m/s in air, no heat");
        c.tunnel.speed = 400.0;
        let w = lattice_limits(&c);
        assert!(w.len() == 1 && w[0].contains("Mach 1.18") && w[0].contains("lattice runs at Mach 0.09"), "{w:?}");
        // the air carries heat, but it does not radiate
        c.tunnel.speed = 10.0;
        let mut heat = fluidcraft_case::setup::Energy::at(293.15);
        c.setup.physics.0[0].energy = Some(heat.clone());
        assert!(lattice_limits(&c).is_empty(), "{:?}", lattice_limits(&c));
        heat.radiation = Some(fluidcraft_case::radiation::Radiation::new(Default::default()));
        c.setup.physics.0[0].energy = Some(heat);
        let w = lattice_limits(&c);
        assert!(w.len() == 1 && w[0].contains("radiation") && w[0].contains("ignores"), "{w:?}");
    }

    /// Walls take the friction of the law of the wall where the cells are too large for the flow, from the Reynolds number at
    /// which the layer beside them is turbulent, or as the wall treatment of the physics says; and a run tells which.
    #[test]
    fn the_wall_treatment_says_which_walls_take_the_law_of_the_wall() {
        use WallTreatment::*;
        let (coarse, fine) = (0.5001, 0.52);
        for (t, slow, fast) in [(AllYPlus, false, true), (LowYPlus, false, false), (WallFunctions, true, true)] {
            assert_eq!([takes_law(t, coarse, 1e4), takes_law(t, coarse, TURBULENT)], [slow, fast], "{t:?}");
            assert!(!takes_law(t, fine, 1e7), "{t:?}: the cells see all of the flow");
        }
        let case = |nu: f64, wall_treatment| {
            let ball = crate::geometry::TriMesh::new(crate::stl::icosphere([0.0; 3], 0.5, 1));
            TunnelCase::new(ball, &TunnelOpts { cells: 8, speed: 1.0, nu, wall_treatment, ..TunnelOpts::default() }, false).unwrap()
        };
        for (nu, t, law) in [(1e-6, AllYPlus, true), (1e-5, AllYPlus, false), (1e-6, LowYPlus, false), (1e-5, WallFunctions, true)] {
            let c = case(nu, t);
            assert_eq!((c.les, c.wall_law, c.summary().contains("law of the wall")), (true, law, law), "{t:?}, nu {nu}: {}", c.summary());
            assert_eq!(c.sim.setup().wall_speeds().is_empty(), !law, "{t:?}, nu {nu}");
        }
        let c = case(0.05, WallFunctions);
        assert!(!c.les && !c.wall_law && !c.summary().contains("law"), "{}", c.summary());
    }

    /// What comes in through the open sides of a room comes out of still air, and no layer holds it back, also where the part has
    /// finer cells round it. In a wind it comes in with the wind, and every side has its damping layer.
    #[test]
    fn a_room_in_still_air_has_open_sides_of_its_own() {
        let open = [[Face::Pressure; 2]; 3];
        let still = TunnelFaces { kinds: open, free_stream: [0.0; 3], ..TunnelFaces::legacy(1.0) };
        let shut = TunnelFaces { kinds: TUNNEL_FACES, velocity: [[[0.0; 3]; 2]; 3], free_stream: [0.0; 3], ..TunnelFaces::legacy(1.0) };
        for (faces, calm) in [(still, true), (shut, true), (TunnelFaces::legacy(1.0), false), (TunnelFaces { kinds: open, ..TunnelFaces::legacy(1.0) }, false)] {
            for (cells, mode) in [(8, RefineMode::default()), (16, RefineMode::Fixed)] {
                let ball = crate::geometry::TriMesh::new(crate::stl::icosphere([0.0; 3], 0.5, 1));
                let refinement = RefineOpts { mode, levels: 1, ..Default::default() };
                let c = TunnelCase::new(ball, &TunnelOpts { cells, nu: 1e-3, faces: Some(faces.clone()), refinement, ..TunnelOpts::default() }, false).unwrap();
                assert_eq!(c.levels(), cells / 8);
                let s = &c.sim.levels_cached().levels[0].solver;
                let strongest = s.nu_extra.iter().fold(0f32, |a, b| a.max(*b));
                assert_eq!((s.calm, s.nu_extra.is_empty(), strongest > 0.05), (calm, calm, !calm), "{cells} cells, {:?}: {strongest}", faces.kinds);
            }
        }
    }

    /// Where a plume rises in still air, the turbulence model counts the strain by what it has over its mean in time, and the mean
    /// follows as fast as the plume goes, not as fast as the speed that is there for reference only. In a wind, or where nothing rises,
    /// the model counts all of the strain.
    #[test]
    fn a_plume_has_its_eddies_over_the_mean() {
        use crate::carried::{Carries, Is, Thing};
        let is = Is::Heat { reference: 293.15, ideal: true };
        let heat = Thing { is, diffusivity: 2e-5, schmidt: 0.85, start: 0.0, lift: [0.0, 0.0, 0.03], level: 0.0, lighter: 1.0 / 293.15, range: [0.0, 100.0] };
        let warm = Carries { things: vec![heat], peak: 5.0, ..Carries::default() };
        let still = TunnelFaces { kinds: [[Face::Pressure; 2]; 3], free_stream: [0.0; 3], ..TunnelFaces::legacy(1.0) };
        let case = |carries: &Carries, faces: &TunnelFaces, speed: f64| {
            let ball = crate::geometry::TriMesh::new(crate::stl::icosphere([0.0; 3], 0.5, 1));
            let o = TunnelOpts { cells: 8, speed, nu: 1.5e-5, faces: Some(faces.clone()), carries: carries.clone(), ..TunnelOpts::default() };
            (TunnelCase::new(ball, &o, false).unwrap(), memory_of(1000, &o))
        };
        for speed in [0.1, 1.0] {
            let (c, memory) = case(&warm, &still, speed);
            let s = c.sim.levels_cached().finest();
            assert!(c.les && c.summary().contains("Smagorinsky LES (shear-improved) switched on"), "{}", c.summary());
            assert_eq!(s.steady_strain().len(), 6 * s.grid.n());
            // (the plume goes a tenth of a cell in a step, and the ball is eight cells across)
            let follows = 0.25 * std::f64::consts::TAU / 3f64.sqrt() * WIND_PEAK_LAT / 8.0;
            assert!((s.steady.follows / follows - 1.0).abs() < 1e-9, "{speed} m/s: {} and not {follows}", s.steady.follows);
            let cold = Carries { peak: 0.0, ..warm.clone() };
            for (carries, faces) in [(&cold, &still), (&warm, &TunnelFaces::legacy(speed))] {
                let (c, less) = case(carries, faces, speed);
                assert!(c.les && c.summary().contains("Smagorinsky LES switched on"), "{}", c.summary());
                assert_eq!((c.sim.levels_cached().finest().steady_strain().len(), memory - less), (0, 24_000));
            }
        }
    }

    /// The mean of the flow begins when the wind has gone through the tunnel twice, in still air when what rises could have gone its
    /// length ten times, and half-way through the run at the latest. A time that the case gives stands. Once it has begun, it goes on
    /// however long the run becomes.
    #[test]
    fn the_mean_of_the_flow_begins_when_the_flow_has_settled() {
        let still = TunnelFaces { kinds: [[Face::Pressure; 2]; 3], free_stream: [0.0; 3], ..TunnelFaces::legacy(1.0) };
        let case = |faces: &TunnelFaces, means: Option<MeansFrom>| {
            let ball = crate::geometry::TriMesh::new(crate::stl::icosphere([0.0; 3], 0.5, 1));
            let carries = crate::carried::Carries { peak: 2.0, ..Default::default() };
            let o = TunnelOpts { cells: 8, speed: 1.0, nu: 1e-3, faces: Some(faces.clone()), carries, means, flow_throughs: 10.0, ..TunnelOpts::default() };
            TunnelCase::new(ball, &o, false).unwrap()
        };
        let from = |c: &TunnelCase| c.sim.setup().looks_at().map(|when| when.from);
        for (faces, passes) in [(TunnelFaces::legacy(1.0), 2.0), (still, 10.0 / 5f64.sqrt())] {
            let mut c = case(&faces, Some(MeansFrom::Settled));
            let settled = passes * c.dims[0] as f64 / c.u_lat;
            let near = |c: &TunnelCase, steps: f64| assert!((from(c).unwrap() as f64 - steps).abs() <= 1.0, "{:?} and not {steps}", from(c));
            near(&c, settled);
            c.run_until(Some(settled as usize));
            near(&c, 0.5 * settled);
            c.run_until(None);
            near(&c, settled);
            // (one look, and then a longer run)
            c.run_until(Some(20));
            near(&c, 10.0);
            let when = c.sim.setup().looks_at().unwrap();
            c.advance(when.from + when.every - 1);
            assert_eq!(c.sim.looks(), 1);
            c.run_until(None);
            near(&c, 10.0);
            let mut c = case(&faces, Some(MeansFrom::Time(1.0)));
            for end in [None, Some(20)] {
                c.run_until(end);
                near(&c, 1.0 / c.dt);
                assert!((c.means_from().unwrap() - 1.0).abs() < 1.5 * c.dt);
            }
            assert_eq!(from(&case(&faces, None)), None);
        }
    }

    /// A card with little room leaves the mean of the flow out rather than the run. One with no room for the grid says so, and one that
    /// cannot be asked says why.
    #[test]
    fn a_full_card_leaves_the_mean_of_the_flow_out() {
        let asks = |with, without, has: u64| room_for_means(with, without, |bytes| Ok(bytes <= has));
        assert_eq!([asks(5 << 30, 4 << 30, 6 << 30), asks(5 << 30, 4 << 30, 9 << 29), asks(4 << 30, 4 << 30, 4 << 30)], [Ok(true), Ok(false), Ok(true)]);
        for (with, without) in [(5 << 30, 4 << 30), (4 << 30, 4 << 30)] {
            let said = asks(with, without, 3 << 30).unwrap_err();
            assert!(said.contains(&memory::size(4 << 30)), "{said}");
        }
        assert_eq!(room_for_means(5, 4, |_| Err("no adapter".to_string())), Err("no adapter".to_string()));
    }

    /// A level keeps the mean of its flow in one buffer, and a card says how large one of those may be. Where the mean of the largest level
    /// is over that, the run goes without the mean, though there is memory enough for it.
    #[test]
    fn a_mean_too_large_to_bind_is_left_out_as_well() {
        let asks = |biggest, most, has: u64| keeps_means_on_card(5 << 30, 4 << 30, biggest, most, |bytes| Ok(bytes <= has));
        assert_eq!(asks(1 << 27, 1 << 28, 6 << 30), Ok(true));
        // (the card has memory enough, and binds less in one buffer than the mean of the largest level takes)
        assert_eq!(asks((1 << 28) + 4, 1 << 28, 6 << 30), Ok(false));
        // (and where even the grid without the mean has no room, that is still what it says)
        let said = asks((1 << 28) + 4, 1 << 28, 3 << 30).unwrap_err();
        assert!(said.contains(&memory::size(4 << 30)), "{said}");
    }

    /// The colours of the quick pictures end at 1.6 times the wind, and at the speed of the plume where that is more: in still air the wind
    /// is there for reference only, and all of a plume would have the last colour.
    #[test]
    fn the_quick_pictures_show_how_fast_a_plume_rises() {
        let ball = || crate::geometry::TriMesh::new(crate::stl::icosphere([0.0; 3], 0.5, 1));
        for (speed, peak, top) in [(1.0, 0.0, 1.6), (1.0, 1.5, 1.6), (1.0, 5.0, 5.0), (0.1, 5.0, 5.0)] {
            let o = TunnelOpts { cells: 8, speed, nu: 1e-3, carries: crate::carried::Carries { peak, ..Default::default() }, ..TunnelOpts::default() };
            let mut c = TunnelCase::new(ball(), &o, false).unwrap();
            let shown = 1.6 * c.picture_speed as f64 * speed / c.u_lat;
            assert!(o.picture_top() == top && (shown / top - 1.0).abs() < 1e-6, "{speed} and {peak} m/s: {} and {shown}", o.picture_top());
            // (the air starts with the speed of the wind, so that is the colour of the first cell)
            let colour = output::sequential((speed / top) as f32);
            assert_eq!(c.speed_slice_xz(1).rgb[..3], colour, "{speed} and {peak} m/s");
        }
    }

    /// What `with_cpu_fallback` did with an `attempt` that works on the devices in `works_on` and that fails on the GPU
    /// the way `gpu_failure` says (`SetupError::Device`, or `SetupError::Case` for a failure that is not the GPU's):
    /// its result, the devices it was tried on, and the reasons given for falling back.
    fn fallback(want_gpu: bool, forced: bool, works_on: [bool; 2], gpu_failure: fn(String) -> SetupError) -> (Result<&'static str, String>, Vec<bool>, Vec<String>) {
        let tried = std::cell::RefCell::new(vec![]);
        let told = std::cell::RefCell::new(vec![]);
        let r = with_cpu_fallback(
            want_gpu,
            forced,
            |gpu| {
                tried.borrow_mut().push(gpu);
                match (gpu, works_on[gpu as usize]) {
                    (true, true) => Ok("gpu"),
                    (false, true) => Ok("cpu"),
                    (true, false) => Err(gpu_failure("no adapter".to_string())),
                    (false, false) => Err(SetupError::Case("out of memory".to_string())),
                }
            },
            |why| told.borrow_mut().push(why.to_string()),
        );
        (r, tried.into_inner(), told.into_inner())
    }

    #[test]
    fn a_gpu_that_cannot_be_used_gives_way_to_the_cpu_unless_forced() {
        let device = SetupError::Device;
        // [works on the CPU, works on the GPU]
        // not asked for: the CPU, once, nothing said
        assert_eq!(fallback(false, false, [true, false], device), (Ok("cpu"), vec![false], vec![]));
        // asked for and working: the GPU, once, nothing said
        assert_eq!(fallback(true, false, [true, true], device), (Ok("gpu"), vec![true], vec![]));
        // asked for and failing: the reason is told, then the CPU
        assert_eq!(fallback(true, false, [true, false], device), (Ok("cpu"), vec![true, false], vec!["no adapter".to_string()]));
        // forced (--gpu): the GPU's error, no second try, nothing said
        assert_eq!(fallback(true, true, [true, false], device), (Err("no adapter".to_string()), vec![true], vec![]));
        assert_eq!(fallback(true, true, [true, true], device), (Ok("gpu"), vec![true], vec![]));
        // the CPU failing too is the error of the run, not the GPU's
        assert_eq!(fallback(true, false, [false, false], device), (Err("out of memory".to_string()), vec![true, false], vec!["no adapter".to_string()]));
    }

    #[test]
    fn a_failure_that_is_not_the_gpus_is_not_tried_again_on_the_cpu() {
        // the set-up itself fails (a refinement that does not fit, a part without extent): any device would, so the
        // error is the run's at once, with no second try and no warning that blames the GPU
        let case = SetupError::Case;
        assert_eq!(fallback(true, false, [true, false], case), (Err("no adapter".to_string()), vec![true], vec![]));
        assert_eq!(fallback(true, true, [true, false], case), (Err("no adapter".to_string()), vec![true], vec![]));
    }

    #[test]
    fn a_set_up_that_fails_on_any_device_is_told_from_a_gpu_that_fails() {
        let o = TunnelOpts { cells: 8, ..Default::default() };
        // a part without extent cannot be set up on any device, and the GPU is not blamed for it
        let flat = || TriMesh::new(vec![[[0.0; 3]; 3]]);
        for gpu in [false, true] {
            assert_eq!(TunnelCase::build(flat(), &o, gpu, None, None).err(), Some(SetupError::Case("the part has no frontal extent".into())), "gpu = {gpu}");
        }
        // a build without GPU support cannot give the GPU, which is the device's failure
        #[cfg(not(feature = "gpu"))]
        {
            let ball = TriMesh::new(stl::icosphere([0.0; 3], 0.5, 1));
            assert!(matches!(TunnelCase::build(ball, &o, true, None, None).err(), Some(SetupError::Device(_))));
        }
    }

    #[test]
    fn the_fallback_repeats_the_whole_attempt() {
        // what `with_cpu_fallback` guarantees, and all that this test shows: an attempt that runs a precursor and then
        // the full case, and fails on the GPU, is made again from its start (the precursor too) on the CPU. That
        // `run_from` puts both stages in one attempt is not tested here: that is the shape of its `setup` closure
        let devices = std::cell::RefCell::new(vec![]);
        let r = with_cpu_fallback(
            true,
            false,
            |gpu| {
                devices.borrow_mut().clear();
                devices.borrow_mut().push(("precursor", gpu));
                if gpu {
                    return Err(SetupError::Device("out of memory on the GPU".to_string()));
                }
                devices.borrow_mut().push(("full case", gpu));
                Ok(())
            },
            |_| {},
        );
        assert_eq!(r, Ok(()));
        assert_eq!(*devices.borrow(), vec![("precursor", false), ("full case", false)]);
    }

    #[test]
    fn the_command_line_refuses_finite_volume_cases() {
        let mut c = crate::case::Case::default();
        assert!(require_lattice(&c).is_ok());
        c.solver.method = crate::case::SolverMethod::FvRans { time: Default::default(), turbulence: Default::default() };
        let e = require_lattice(&c).unwrap_err().to_string();
        assert!(e.contains(&c.solver.method.describe()), "{e}");
        assert!(e.contains("lattice Boltzmann cases only") && e.contains("FluidCraft Studio") && e.contains("fluidcraft-mcp --headless"), "{e}");
        c.solver.method = crate::case::SolverMethod::FvDensity { flux: Default::default(), time: Default::default() };
        let e = require_lattice(&c).unwrap_err().to_string();
        assert!(e.contains("density-based"), "{e}");
        // run_from stops at it before it reads anything
        c.tunnel.stl = PathBuf::from("does-not-exist.stl");
        c.tunnel.out = std::env::temp_dir().join(format!("fluidcraft-fv-refused-{}", std::process::id()));
        let e = run_from(&c, None).unwrap_err().to_string();
        assert!(e.contains("lattice Boltzmann cases only"), "{e}");
        assert!(!c.tunnel.out.exists(), "nothing was made");
    }

    #[test]
    fn case_file_round_trip() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-case-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let o = TunnelOpts { stl: PathBuf::from("part.stl"), speed: 15.0, cells: 24, ..Default::default() };
        let p = dir.join("a.fluidcraft.toml");
        o.save(&p).unwrap();
        let back = TunnelOpts::load(&p).unwrap();
        assert_eq!(back.stl, dir.join("part.stl"));
        assert_eq!(back.speed, 15.0);
        assert_eq!(back.cells, 24);
        fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn case_file_init_settings() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-init-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let p = dir.join("a.fluidcraft.toml");
        let mut o = TunnelOpts::default();
        o.init.mode = InitMode::Precursor;
        o.init.precursor.coarsen = 4;
        o.init.precursor.max_reynolds = 250.0;
        o.save(&p).unwrap();
        let back = TunnelOpts::load(&p).unwrap();
        assert_eq!(back.init, o.init);
        // case files written before initial conditions existed start from the free stream
        fs::write(&p, "fluidcraft_case = 1\n[tunnel]\nspeed = 12.0\n").unwrap();
        assert_eq!(TunnelOpts::load(&p).unwrap().init.mode, InitMode::Freestream);
        fs::remove_dir_all(&dir).ok();
    }

    fn mean_ux(c: &mut TunnelCase) -> f64 {
        let (_, u) = c.sim.state().fields();
        u.iter().map(|v| v[0] as f64).sum::<f64>() / u.len() as f64
    }

    #[test]
    fn initial_field_modes() {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let mut o = TunnelOpts { cells: 8, flow_throughs: 0.05, ..Default::default() };
        o.init.mode = InitMode::Rest;
        let mut rest = TunnelCase::new(TriMesh::new(tris.clone()), &o, false).unwrap();
        assert_eq!(mean_ux(&mut rest), 0.0);
        o.init.mode = InitMode::Freestream;
        let mut fs = TunnelCase::new(TriMesh::new(tris.clone()), &o, false).unwrap();
        assert!(mean_ux(&mut fs) > 0.9 * U_LAT);
        assert!(fs.init_note.contains("free-stream"));
    }

    /// A flow may start with a weak swirl round the part, so that a part that is the same on both sides does not keep its
    /// wake even: the force across the wind is there at once, and without the swirl it is only rounding.
    #[test]
    fn a_disturbed_start_is_uneven() {
        let ball = || TriMesh::new(stl::icosphere([0.0; 3], 0.5, 2));
        let fixed = RefineOpts { mode: RefineMode::Fixed, levels: 1, margin: 0.2, wake: 0.2, ..Default::default() };
        for (collision, refinement) in [(Collision::Trt, RefineOpts::default()), (Collision::Cumulant, RefineOpts::default()), (Collision::Cumulant, fixed)] {
            let start = |disturbance: f64| {
                let init = InitOpts { disturbance, ..Default::default() };
                TunnelCase::new(ball(), &TunnelOpts { cells: 16, flow_throughs: 1.0, collision, refinement: refinement.clone(), init, ..Default::default() }, false).unwrap()
            };
            let mut c = start(START_DISTURBANCE);
            assert!(c.init_note.contains("a swirl of 2"), "{}", c.init_note);
            let u = c.u_lat;
            let mut at = |p: V3| c.sim.state().sample_moments(p).1.map(|v| v / u);
            // ahead of the ball it goes one way, behind it the other way, and none of it reaches the sides
            let ([a, b], side) = ([-1.0, 1.0].map(|x| at([x, 0.0, 0.0])), at([1.0, 1.9, 0.0]));
            assert!((a[1] + 0.02).abs() < 1e-3 && (b[1] - 0.02).abs() < 1e-3 && a[2].abs() < 1e-3, "{collision:?}: {a:?}, {b:?}");
            assert!((a[0] - 1.0).abs() < 1e-3 && side[1].abs() < 1e-3, "{collision:?}: {a:?}, {side:?}");
            let across = |c: &mut TunnelCase| {
                let s = c.advance(60);
                s.force[1].hypot(s.force[2]) / s.force[0].abs()
            };
            let (with, without) = (across(&mut c), across(&mut start(0.0)));
            assert!(with > 2e-3 && without < 1e-4, "{collision:?}: {with:.1e} with the swirl, {without:.1e} without");
        }
    }

    /// The swirl a flow starts with does not go through a ground or a mirror.
    #[test]
    fn a_disturbed_start_keeps_to_its_side_of_a_wall() {
        let mut kinds = TUNNEL_FACES;
        kinds[2][0] = Face::Symmetry;
        let v = swirl(1.0, [0.0; 3], 1.0, closed_sides(([-2.0, -2.0, -0.5], [2.0; 3]), &kinds));
        assert_eq!(v([0.0, 0.0, -0.5]), [0.0; 3]);
        assert_eq!(v([0.0, 0.0, 0.0]), [0.0, 0.0, 1.0]);
        let (low, high) = (v([0.0, 0.0, -0.25])[2], v([0.0, 0.0, 0.25])[2]);
        assert!((low - 0.5 * high).abs() < 1e-12, "{low} and {high}");
    }

    #[test]
    fn precursor_seeds_full_case() {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let mut o = TunnelOpts { cells: 16, flow_throughs: 0.05, collision: Collision::Cumulant, ..Default::default() };
        o.init.mode = InitMode::Precursor;
        o.init.precursor.flow_throughs = 0.2;
        let mut pre = TunnelCase::precursor(TriMesh::new(tris.clone()), &o, false).unwrap().unwrap();
        assert!(pre.is_precursor && !pre.les);
        assert_eq!(pre.cells_across, 8);
        assert_eq!(pre.sim.setup().collision, Collision::Trt);
        while !pre.done() {
            pre.advance(50);
        }
        // the precursor's flow has slowed down in front of the sphere; the full case must
        // start with that, not with the free stream
        let probe = |c: &mut TunnelCase| {
            let x = -0.6; // just upstream of the sphere (radius 0.5, centred at the origin)
            c.sim.state().sample_moments([x, 0.0, 0.0]).1[0]
        };
        let u_pre = probe(&mut pre);
        assert!(u_pre < 0.8 * U_LAT, "precursor stagnation: {u_pre}");
        let mut full = TunnelCase::from_precursor(TriMesh::new(tris), &o, false, pre).unwrap();
        assert!(!full.is_precursor);
        assert_eq!(full.sim.setup().collision, Collision::Cumulant);
        let u_full = probe(&mut full);
        assert!((u_full - u_pre).abs() < 0.2 * U_LAT, "seeded {u_full} vs precursor {u_pre}");
        assert!(full.init_note.contains("simplified run"));
        let s = full.advance(20);
        assert!(s.force.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn small_tunnel_runs() {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let o = TunnelOpts { cells: 8, flow_throughs: 0.05, ..Default::default() };
        let mut c = TunnelCase::new(TriMesh::new(tris), &o, false).unwrap();
        let s = c.advance(20);
        assert_eq!(s.step, 20);
        assert!(s.force.iter().all(|v| v.is_finite()));
        let img = c.speed_slice_xy(1);
        assert_eq!((img.w, img.h), (c.dims[0], c.dims[1]));
    }

    /// The pictures of a part on its road go through the part, where the middle of the tunnel is over its roof; those
    /// of one in the free air go through the middle.
    #[test]
    fn the_pictures_cut_through_the_part() {
        let ball = |z: f64, sides: [f64; 6], levels: usize| {
            let refinement = RefineOpts { mode: RefineMode::Fixed, levels, wake: 1.0, ..Default::default() };
            let mut faces = TunnelFaces::legacy(10.0);
            if sides[4] == 0.0 {
                faces.kinds[2][0] = Face::Symmetry;
            }
            let domain = Some(fluidcraft_case::setup::Domain::part_lengths(sides));
            let o = TunnelOpts { cells: 8, domain, faces: Some(faces), refinement, ..Default::default() };
            TunnelCase::new(TriMesh::new(stl::icosphere([0.0, 0.0, z], 0.5, 2)), &o, false).unwrap()
        };
        let free = ball(0.0, [2.0; 6], 0);
        assert_eq!(free.cuts, [free.dims[1] / 2, free.dims[2] / 2]);
        for levels in [0, 1] {
            let mut c = ball(0.5, [2.0, 2.0, 2.0, 2.0, 0.0, 3.0], levels);
            let g = c.sim.setup().grid;
            let [y, z] = c.cuts;
            let at = g.center(0, y, z);
            assert!(y == c.dims[1] / 2 && (at[2] - 0.5).abs() <= g.dx, "{levels} levels: {at:?}");
            // so the ball is on both, where the wind still blows as it comes in
            for (picture, up, cells) in [(c.speed_slice_xy(1), y, c.dims[1]), (c.speed_slice_xz(1), z, c.dims[2])] {
                let row = picture.h - 1 - up * (picture.h / cells);
                let pixel = |x: f64| {
                    let i = ((x - g.origin[0]) / g.dx).round() as usize * (picture.w / c.dims[0]);
                    &picture.rgb[3 * (row * picture.w + i)..][..3]
                };
                assert_ne!(pixel(0.0), pixel(-1.5), "{levels} levels: nothing of the ball");
            }
        }
    }

    /// Reports of the force on each half of the [`named_ball`], along the wind and up.
    fn on_each_half() -> Vec<crate::case::SurfaceLoadSpec> {
        let force = crate::case::LoadKind::Force { direction: [0.6, 0.0, 0.8] };
        ["Part/Front", "Part/Back"].map(|s| crate::case::SurfaceLoadSpec { surfaces: vec![s.into()], load: force }).into()
    }

    /// Runs of the [`named_ball`] whose walls take the friction of the law of the wall, as its Reynolds number has it;
    /// whose walls hold the fluid; and whose front turns too, while the wind comes up from rest.
    fn balls() -> [TunnelOpts; 3] {
        let law = TunnelOpts { cells: 8, ..Default::default() };
        let holds = TunnelOpts { wall_treatment: WallTreatment::LowYPlus, ..law.clone() };
        let motion = crate::solver::Motion { turn: [0.0, 10.0, 0.0], ..Default::default() };
        let front = crate::moving::MovingWall { surface: "Part/Front".into(), motion, peak: 5.0 };
        let turns = TunnelOpts { moving: vec![front], init: InitOpts { mode: InitMode::Rest, ..Default::default() }, ..holds.clone() };
        [law, holds, turns]
    }

    /// The step, the force and the moment of a sample, and the force on each half of the ball.
    type Told = (usize, [f64; 3], [f64; 3], [f64; 2]);

    /// What a sample tells: the halves together are the whole, but for the rounding of each link of its walls.
    fn told(c: &TunnelCase, s: &Sample) -> Told {
        let halves = [s.loads[0].1, s.loads[1].1];
        let off = halves[0] + halves[1] - 0.6 * s.force[0] - 0.8 * s.force[2];
        let tol = 1e-8 * c.unassigned_links().1 as f64 * c.force_scale;
        assert!(off.abs() <= tol, "step {}: {halves:?} make up {:?} (within {tol:e})", s.step, s.force);
        (s.step, s.force, s.moment, halves)
    }

    /// Whether samples tell the same. A graphics card adds up in single precision, and may do it in any order.
    fn tell_the_same(a: &[Told], b: &[Told], gpu: bool, what: &str) {
        assert_eq!(a.len(), b.len(), "{what}");
        for (a, b) in a.iter().zip(b) {
            let tol = if gpu { 1e-5 * b.1.iter().chain(&b.2).map(|v| v.abs()).sum::<f64>() } else { 0.0 };
            let same = |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(a, b)| (a - b).abs() <= tol);
            assert!(a.0 == b.0 && same(&a.1, &b.1) && same(&a.2, &b.2) && same(&a.3, &b.3), "{what}: {a:?} against {b:?}");
        }
    }

    /// How many steps a run submits at a time follows the speed of the computer: its samples, on the whole part and on
    /// its surfaces, its residuals and the steps at which a refinement that follows the flow moves come out the same.
    fn however_the_steps_are_cut_up(gpu: bool) {
        let [law, holds, turns] = balls();
        let fixed = RefineOpts { mode: RefineMode::Fixed, levels: 1, wake: 1.0, ..Default::default() };
        let follows = RefineOpts { dynamic: true, threshold: 0.01, interval: 0.03, ..fixed.clone() };
        let one = RefineOpts::default();
        for (ball, refinement) in [(&law, &one), (&law, &fixed), (&law, &follows), (&holds, &fixed), (&turns, &one), (&turns, &fixed)] {
            let run = |chunks: &[usize]| {
                let o = TunnelOpts { refinement: refinement.clone(), ..ball.clone() };
                let mut c = TunnelCase::new(named_ball(), &o, gpu).unwrap();
                assert_eq!((c.sim.is_gpu(), c.wall_law), (gpu, std::ptr::eq(ball, &law)));
                c.set_surface_reports(on_each_half());
                c.total_steps = 100;
                c.sample_every(12);
                let mut chunks = chunks.iter().cycle();
                let (mut samples, mut residuals) = (vec![], vec![]);
                while !c.done() || c.in_flight() > 0 {
                    while c.in_flight() < 2 && c.submit(*chunks.next().unwrap(), Planes::default()) > 0 {}
                    let (s, _, r) = c.collect(1).unwrap();
                    residuals.extend(r.map(|r| (s.step, r)));
                    if c.sample_ends(s.step) {
                        samples.push(told(&c, &s));
                    }
                }
                (samples, residuals, c.regrids.iter().map(|r| r.0).collect::<Vec<_>>())
            };
            let whole = run(&[usize::MAX]);
            assert_eq!(whole.0.iter().map(|s| s.0).collect::<Vec<_>>(), [12, 24, 36, 48, 60, 72, 84, 96]);
            assert_eq!(whole.1.iter().map(|r| r.0).collect::<Vec<_>>(), [12, 48, 84], "every 32 steps at least, at the end of a sample");
            assert_eq!(whole.2.is_empty(), !refinement.dynamic, "{:?}", whole.2);
            for chunks in [&[1][..], &[5, 2, 7], &[11, 13]] {
                let cut = run(chunks);
                let what = format!("{chunks:?}, {refinement:?}, {:?}, {:?}", ball.wall_treatment, ball.moving);
                assert_eq!((&cut.1, &cut.2), (&whole.1, &whole.2), "{what}");
                tell_the_same(&cut.0, &whole.0, gpu, &what);
            }
        }
    }

    #[test]
    fn samples_are_the_same_however_the_steps_are_cut_up() {
        however_the_steps_are_cut_up(false);
    }

    #[cfg(feature = "gpu")]
    #[test]
    fn samples_are_the_same_however_the_steps_are_cut_up_gpu() {
        however_the_steps_are_cut_up(true);
    }

    /// The thrust of air that comes out of a part's surface while it comes up to speed is over the steps of its sample too,
    /// however they are cut up.
    fn what_blows_out_of_a_ball_is_cut_up(gpu: bool) {
        let front = "Part/Front".to_string();
        let mouth = crate::carried::Opens { name: front.clone(), surfaces: vec![(front, 0.5 * std::f64::consts::PI)], speed: 5.0, has: vec![] };
        let carries = crate::carried::Carries { mouths: vec![mouth], ..Default::default() };
        let still = InitOpts { mode: InitMode::Rest, ..Default::default() };
        let one = TunnelOpts { cells: 8, carries, init: still, wall_treatment: WallTreatment::LowYPlus, ..Default::default() };
        let finer = RefineOpts { mode: RefineMode::Fixed, levels: 1, wake: 1.0, ..Default::default() };
        for o in [one.clone(), TunnelOpts { refinement: finer, ..one }] {
            let run = |chunk: usize| {
                let mut c = TunnelCase::new(named_ball(), &o, gpu).unwrap();
                assert_eq!((c.sim.is_gpu(), c.wall_law), (gpu, false));
                c.total_steps = 36;
                c.sample_every(12);
                c.set_surface_reports(on_each_half());
                let mut samples = vec![];
                while !c.done() || c.in_flight() > 0 {
                    while c.in_flight() < 2 && c.submit(chunk, Planes::default()) > 0 {}
                    let (s, ..) = c.collect(1).unwrap();
                    if c.sample_ends(s.step) {
                        samples.push([s.force[0], s.loads[0].1, s.loads[1].1]);
                    }
                }
                samples
            };
            let whole = run(12);
            assert_eq!(whole.len(), 3);
            for chunk in [5, 1] {
                for (a, b) in run(chunk).iter().zip(&whole) {
                    // a graphics card adds the force up in single precision
                    let near = if gpu { 2e-5 } else { 1e-12 } * b.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
                    assert!(a.iter().zip(b).all(|(a, b)| (a - b).abs() <= near), "{chunk} at a time: {a:?} against {b:?}");
                }
            }
        }
    }

    #[test]
    fn what_blows_out_of_a_part_is_the_same_however_the_steps_are_cut_up() {
        what_blows_out_of_a_ball_is_cut_up(false);
    }

    #[cfg(feature = "gpu")]
    #[test]
    fn what_blows_out_of_a_part_is_the_same_however_the_steps_are_cut_up_gpu() {
        what_blows_out_of_a_ball_is_cut_up(true);
    }

    /// A run that stops in the middle of a sample and goes on from its saved state gives the samples of the run that
    /// never stopped, on the whole part and on its surfaces: the steps before the stop count in the first one.
    fn a_sample_goes_on_after_a_stop(gpu: bool) {
        balls().iter().for_each(|ball| a_sample_of_a_ball_goes_on(ball, gpu));
    }

    fn a_sample_of_a_ball_goes_on(ball: &TunnelOpts, gpu: bool) {
        let make = |part: TriMesh| {
            let mut c = TunnelCase::new(part, ball, gpu).unwrap();
            assert_eq!(c.sim.is_gpu(), gpu);
            c.sample_every(12);
            c.set_surface_reports(on_each_half());
            c
        };
        let run = |c: &mut TunnelCase, end: usize| {
            let mut samples = vec![];
            c.total_steps = end;
            while !c.done() || c.in_flight() > 0 {
                while c.in_flight() < 2 && c.submit(5, Planes::default()) > 0 {}
                let (s, ..) = c.collect(1).unwrap();
                if c.sample_ends(s.step) {
                    samples.push(told(c, &s));
                }
            }
            samples
        };
        let unbroken = run(&mut make(named_ball()), 48);
        assert_eq!(unbroken.iter().map(|s| s.0).collect::<Vec<_>>(), [12, 24, 36, 48]);
        for stop in [17, 24, 35] {
            let mut first = make(named_ball());
            let mut samples = run(&mut first, stop);
            let state = fluidcraft_case::Reader::new(crate::lbm::state_bytes(&mut first)).unwrap();
            let mut second = make(named_ball());
            crate::lbm::read_state(&mut second, &state).unwrap();
            assert_eq!(second.sim.sums().steps, stop % 12);
            samples.extend(run(&mut second, 48));
            tell_the_same(&samples, &unbroken, gpu, &format!("stopped after {stop}"));
            // sums of other surfaces are no use to it: the sample starts where the run goes on
            let mut other = make(TriMesh::new(stl::icosphere([0.0; 3], 0.5, 2)));
            crate::lbm::read_state(&mut other, &state).unwrap();
            assert_eq!((other.step, other.sim.sums().steps), (stop, 0));
        }
    }

    #[test]
    fn a_sample_goes_on_after_a_stop_on_the_processor() {
        a_sample_goes_on_after_a_stop(false);
    }

    #[cfg(feature = "gpu")]
    #[test]
    fn a_sample_goes_on_after_a_stop_gpu() {
        a_sample_goes_on_after_a_stop(true);
    }

    #[test]
    fn double_precision_tunnel_matches_single() {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let run = |precision: Precision| {
            let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 1, wake: 1.0, ..Default::default() };
            let o = TunnelOpts { cells: 8, flow_throughs: 0.05, refinement, precision, ..Default::default() };
            let mut c = TunnelCase::new(TriMesh::new(tris.clone()), &o, false).unwrap();
            assert!(c.sim.levels_cached().levels.iter().all(|l| l.solver.precision() == precision));
            c.advance(30).cd
        };
        let (a, b) = (run(Precision::Single), run(Precision::Double));
        assert!(b.is_finite() && ((a - b) / b).abs() < 1e-3, "C_D single {a}, double {b}");
    }

    #[test]
    fn refined_tunnel_runs() {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 2, wake: 1.0, ..Default::default() };
        let o = TunnelOpts { cells: 16, flow_throughs: 0.05, refinement, ..Default::default() };
        let mut c = TunnelCase::new(TriMesh::new(tris), &o, false).unwrap();
        assert_eq!(c.levels(), 3);
        assert_eq!(c.cells_across, 16);
        // the coarsest level has 4 cells across the part
        assert!((c.dx - 0.25).abs() < 1e-12, "coarse dx {}", c.dx);
        assert!(c.total_cells() * 4 < c.cells() * 64, "refinement should save cells");
        assert!(c.cell_updates_per_step() > c.total_cells());
        let s = c.advance(5);
        assert_eq!(s.step, 5);
        assert!(s.force.iter().all(|v| v.is_finite()) && s.force[0] > 0.0, "{:?}", s.force);
        let img = c.speed_slice_xy(4);
        assert_eq!((img.w, img.h), (4 * c.dims[0], 4 * c.dims[1]));
        assert!(c.summary().contains("refinement: 3 levels"));
        // auto: 32 cells across → 2 levels, never fewer than 4 coarse cells across
        let auto = RefineOpts { mode: RefineMode::Auto, ..Default::default() };
        assert_eq!(auto.levels_for(32), 2);
        assert_eq!(auto.levels_for(256), 3);
        assert_eq!(auto.levels_for(8), 0);
        assert_eq!(RefineOpts { mode: RefineMode::Fixed, levels: 4, wake: 1.0, ..Default::default() }.levels_for(16), 2);
    }

    /// The tunnel's sides as the case's boundaries make them: mirror sides (the template's slip
    /// walls), and a second inlet on the floor blowing up; with refinement levels too.
    #[test]
    fn a_tunnel_runs_with_the_faces_its_boundaries_make() {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let mut faces = TunnelFaces::legacy(10.0);
        faces.kinds = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Velocity, Face::Symmetry]];
        faces.velocity[2][0] = [0.0, 0.0, 2.0];
        let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 1, wake: 1.0, ..Default::default() };
        let o = TunnelOpts { cells: 8, flow_throughs: 0.05, refinement, faces: Some(faces), ..Default::default() };
        let mut c = TunnelCase::new(TriMesh::new(tris), &o, false).unwrap();
        let s = c.advance(30);
        assert!(s.force.iter().all(|v| v.is_finite()) && s.force[0] > 0.0, "{:?}", s.force);
        // the floor's inlet lifts the ball, the free stream pushes it back
        assert!(s.force[2] > 0.0, "{:?}", s.force);
    }

    /// The refinement boxes stay clear of the damping layer at the tunnel's open sides, so none
    /// holds a part standing on a floor that is one: that must be refused. Before, the finest level
    /// (the only one with the part in it) lay above it and the run reported no drag.
    #[test]
    fn a_part_the_refinement_boxes_cannot_hold_is_refused() {
        // a slab from the floor (at z = 0) up, or floating at z, where the floor holds the air at the
        // speed of the stream
        let slab = |z: f64, h: f64| box_tris([0.0, 0.0, z], [1.0, 1.0, z + h]);
        let faces = TunnelFaces::legacy(10.0);
        let domain = fluidcraft_case::setup::Domain::part_lengths([2.0, 5.0, 1.5, 1.5, 0.0, 3.0]);
        let opts = |levels| {
            let refinement = RefineOpts { mode: if levels == 0 { RefineMode::Off } else { RefineMode::Fixed }, levels, wake: 1.0, ..Default::default() };
            TunnelOpts { cells: 32, flow_throughs: 0.05, refinement, faces: Some(faces.clone()), domain: Some(domain.clone()), ..Default::default() }
        };
        let uniform = TunnelCase::new(TriMesh::new(slab(0.0, 0.5)), &opts(0), false).unwrap().advance(20).force;
        assert!(uniform[0] > 0.0, "{uniform:?}");
        // wholly under the finest box (all drag lost), and one slab there with another the box
        // holds (part of the drag lost)
        let under = [(1, slab(0.0, 0.5)), (2, slab(0.0, 0.75)), (1, [slab(0.0, 0.25), slab(1.75, 0.25)].concat())];
        for (levels, tris) in under {
            let refused = TunnelCase::new(TriMesh::new(tris.clone()), &opts(levels), false).map(|mut c| c.advance(20).force);
            let why = refused.expect_err("a run whose drag misses the slab on the floor");
            assert!(why.contains("refinement") && why.contains("below"), "{why}");
            assert_eq!(lattice_mesh(TriMesh::new(tris.clone()), &opts(levels)).err().as_ref(), Some(&why));
            let (lo, hi) = TriMesh::new(tris).aabb();
            assert_eq!(level_grids(std::array::from_fn(|a| hi[a] - lo[a]), &opts(levels)).err(), Some(why));
        }
    }

    /// The sides of the tunnel lie where the domain has them on cells of every size, or up to half a cell off where the
    /// cells do not fill the room: the ground and the side that is closest to the part never do. A part that goes from side
    /// to side goes all the way.
    #[test]
    fn the_sides_of_the_tunnel_lie_where_the_domain_has_them() {
        let (lo, size) = ([10.0, -4.0, 2.0], [1.3, 1.0, 0.7]);
        for lengths in [[2.0, 5.0, 1.5, 1.5, 1.5, 1.5], [2.0, 5.0, 1.0, 2.0, 0.0, 3.0], [4.0, 3.0, 0.0, 0.0, 2.0, 1.0]] {
            let domain = fluidcraft_case::setup::Domain::part_lengths(lengths);
            let e = domain.metres(size);
            for (side, ground) in [(Face::Velocity, Face::Velocity), (Face::Symmetry, Face::Wall), (Face::Wall, Face::Symmetry)] {
                let mut faces = TunnelFaces::legacy(1.0);
                faces.kinds[1..].copy_from_slice(&[[side; 2], [ground, side]]);
                for cells in [4, 7, 16, 33] {
                    let g = tunnel_lattice(lo, size, cells, Some(&domain), Some(&faces));
                    assert_eq!(layout(size, cells, Some(&domain), Some(&faces)), (g.dims(), g.dx));
                    for a in 0..3 {
                        // a mirror acts half a cell outside the outermost cells' centres, any other side half a cell inside them
                        let inside = faces.kinds[a].map(|f| if f == Face::Symmetry { -0.5 } else { 0.5 });
                        let last = g.origin[a] + (g.dims()[a] - 1) as f64 * g.dx;
                        let out = [(lo[a] - e[a][0] - g.origin[a]) / g.dx - inside[0], (last - lo[a] - size[a] - e[a][1]) / g.dx - inside[1]];
                        let still = if (a, ground) != (2, Face::Velocity) && a == 2 || e[a][0] < e[a][1] { Some(0) } else { (e[a][1] < e[a][0]).then_some(1) };
                        let said = format!("{lengths:?}, {side:?} on {ground:?}, {cells} cells, axis {a}: the sides are {out:?} cells further out");
                        let wide = size[a] / g.dx;
                        if e[a] == [0.0; 2] {
                            assert!(out.iter().all(|o| (-0.5..1e-6).contains(o)), "{said}");
                        } else if still.is_none() && (wide - wide.round()).abs() < 1e-9 {
                            // (whole cells on each side of a part that is a whole number of them wide)
                            let beside = e[a][0] / g.dx + out[0];
                            assert!((out[0] - out[1]).abs() < 1e-9 && out[0].abs() < 0.5 + 1e-9 && (beside - beside.round()).abs() < 1e-9, "{said}");
                        } else {
                            assert!((out[0] + out[1]).abs() < 0.5 + 1e-9, "{said}");
                            assert!(still.map_or(out[0] - out[1], |s| out[s]).abs() < 1e-9, "{said}");
                        }
                    }
                }
            }
        }
    }

    /// A part in the middle that is alike on both sides is so in the cells too, however many of them go across it and wherever the
    /// domain has its sides: as many cells as it is wide, and as many beside it on each side.
    #[test]
    fn a_part_in_the_middle_is_alike_on_both_sides_in_the_cells() {
        for cells in [5, 8, 9, 16] {
            for beside in [0.8, 1.0, 1.31, 1.5, 1.7] {
                let domain = fluidcraft_case::setup::Domain::part_lengths([1.0, 1.0, beside, beside, beside, beside]);
                let (lo, hi) = ([0.3, -0.5, 1.2], [0.8, 0.5, 2.2]);
                let mut faces = TunnelFaces::legacy(1.0);
                faces.kinds[1..].copy_from_slice(&[[Face::Pressure; 2]; 2]);
                let g = tunnel_lattice(lo, [0, 1, 2].map(|a| hi[a] - lo[a]), cells, Some(&domain), Some(&faces));
                let solid = TriMesh::new(box_tris(lo, hi)).voxelize(&g);
                for a in 1..3 {
                    let at = solid.iter().map(|&i| g.coords3(i)[a]);
                    let (first, last) = (at.clone().min().unwrap(), at.max().unwrap());
                    let said = format!("{cells} cells, {beside} beside, axis {a}: cells {first} to {last} of {}", g.dims()[a]);
                    assert_eq!((last + 1 - first, first), (cells, g.dims()[a] - 1 - last), "{said}");
                }
            }
        }
    }

    /// The layer that damps waves has as much of its viscosity on larger cells, within a tenth, and reaches as deep.
    #[test]
    fn the_damping_layer_is_as_deep_and_as_strong_on_larger_cells() {
        for cells in [16, 32, 100] {
            let w = sponge_width(cells);
            // physically, over the layers of cells inside the side's plane: what each has, and how thick it is
            let all = |levels: usize| {
                let larger = 1 << levels;
                let dims = [w + 4; 3];
                let faces = [[Face::Velocity, Face::Periodic], [Face::Periodic; 2], [Face::Periodic; 2]];
                let layer = |i: usize| crate::solver::sponge_at(dims, &faces, [i, 5, 5], w, SPONGE_VISCOSITY, larger);
                assert!(layer(damped_layers(cells, levels) - 1) > 0.0 && layer(damped_layers(cells, levels)) == 0.0, "{cells} cells, {levels} levels");
                (1..dims[0]).map(|i| layer(i) * (larger * larger) as f64).sum::<f64>()
            };
            for levels in 1..=2 {
                assert!((all(levels) / all(0) - 1.0).abs() < 0.1, "{cells} cells, {levels} levels: {} against {}", all(levels), all(0));
            }
        }
    }

    /// On ground that is a wall or slides along the finest box holds what stands on it, down to the ground itself, however
    /// many levels there are: every level has the ground in the plane of the domain's z_min.
    #[test]
    fn a_part_on_the_ground_is_in_the_finest_box() {
        let slab = || TriMesh::new(box_tris([0.0, 0.0, 3.0], [1.0, 1.0, 3.5]));
        let domain = fluidcraft_case::setup::Domain::part_lengths([2.0, 5.0, 1.5, 1.5, 0.0, 3.0]);
        for (ground, solid) in [(Face::Wall, 1), (Face::Symmetry, 0)] {
            let mut faces = TunnelFaces::legacy(10.0);
            faces.kinds[2][0] = ground;
            let mut volume = vec![];
            for levels in 0..3 {
                let refinement = RefineOpts { mode: if levels == 0 { RefineMode::Off } else { RefineMode::Fixed }, levels, wake: 1.0, ..Default::default() };
                let o = TunnelOpts { cells: 32, flow_throughs: 0.05, refinement, faces: Some(faces.clone()), domain: Some(domain.clone()), ..Default::default() };
                let mut c = TunnelCase::new(slab(), &o, false).unwrap();
                assert_eq!(c.levels(), levels + 1);
                let force = c.advance(20).force;
                assert!(force[0] > 0.0 && force.iter().all(|f| f.is_finite()), "{ground:?}, {levels} levels: {force:?}");
                let r = c.sim.levels_cached();
                for lv in &r.levels {
                    let g = lv.solver.grid;
                    assert!((g.origin[2] + (solid as f64 - 0.5) * g.dx - 3.0).abs() < 1e-9, "{ground:?}, {levels} levels: {:?} on cells of {}", g.origin, g.dx);
                }
                // all of the slab is in the finest box
                let s = r.finest();
                volume.push(s.flags.iter().filter(|f| **f == crate::solver::BODY).count());
                let m = lattice_mesh(slab(), &o).unwrap();
                assert_eq!(m.levels(), levels + 1);
                assert_eq!(m.finer.last().map_or(m.grid.dims(), |f| f.grid.dims()), s.grid.dims());
                assert_eq!(level_grids([1.0, 1.0, 0.5], &o).unwrap().iter().map(|g| g.n()).sum::<usize>(), r.cells().0);
            }
            assert_eq!(volume, [volume[0]; 3], "{ground:?}");
        }
    }

    /// The simplified run's boxes stay further from an open floor than the full run's: it runs
    /// without them rather than refusing a case the full run can do.
    #[test]
    fn a_precursor_whose_boxes_miss_the_part_runs_without_them() {
        let faces = TunnelFaces::legacy(10.0);
        let domain = fluidcraft_case::setup::Domain::part_lengths([2.0, 5.0, 2.5, 2.5, 1.0, 3.0]);
        let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 1, wake: 1.0, ..Default::default() };
        let init = InitOpts { mode: InitMode::Precursor, ..Default::default() };
        let o = TunnelOpts { cells: 16, flow_throughs: 0.05, refinement, faces: Some(faces), domain: Some(domain), init, ..Default::default() };
        let plate = || TriMesh::new(box_tris([0.0; 3], [1.0, 1.0, 0.25]));
        assert_eq!(TunnelCase::new(plate(), &o, false).unwrap().levels(), 2);
        assert_eq!(TunnelCase::precursor(plate(), &o, false).unwrap().unwrap().levels(), 1);
    }

    /// A wind profile over ground with roughness 0.5 m, wind 10 m/s at 10 m.
    fn town_wind() -> fluidcraft_case::wind::WindProfile {
        fluidcraft_case::wind::WindProfile { reference_height: 10.0, roughness_length: 0.5, ground: None, gusts: None }
    }

    /// The tunnel of a wind study: the wind's profile on the inlet, open sides and sky, a wall
    /// for the ground.
    fn windy_faces() -> TunnelFaces {
        let mut f = TunnelFaces::legacy(10.0);
        f.kinds = [[Face::Velocity, Face::Pressure], [Face::Symmetry; 2], [Face::Wall, Face::Symmetry]];
        f.wind[0][0] = Some(town_wind());
        f.free_wind = Some(town_wind());
        f
    }

    #[test]
    fn a_wind_profile_is_the_log_law_on_the_inlet_and_in_the_start_field() {
        let grid = Grid::new([40, 20, 30], [-20.0, -10.0, 0.0], 1.0);
        let scale = 0.005;
        // the ground wall is half a cell above the first layer's centres
        let want = |z: f64| scale * town_wind().over(0.5).speed(10.0, z);
        let v = windy_faces().velocity_fn(&grid, scale);
        for x in [-20.0, 0.0] {
            for z in [1.0, 10.5, 25.0] {
                let u = v([x, 0.0, z]);
                assert!((u[0] - want(z)).abs() < 1e-12 && u[1] == 0.0 && u[2] == 0.0, "x {x}, z {z}: {u:?} against {}", want(z));
            }
        }
        assert!((v([-20.0, 0.0, 10.5])[0] - 10.0 * scale).abs() < 1e-12, "the wind's speed at the reference height");
        assert_eq!(v([-20.0, 0.0, 0.0])[0], 0.0);
        // a mirror floor lies half a cell below the first layer
        let mut f = windy_faces();
        f.kinds[2][0] = Face::Symmetry;
        let u = f.velocity_fn(&grid, scale)([-20.0, 0.0, 9.5]);
        assert!((u[0] - 10.0 * scale).abs() < 1e-12, "{u:?}");
        // without a profile the speed is the same at every height
        let flat = TunnelFaces::legacy(10.0).velocity_fn(&grid, scale);
        assert_eq!(flat([0.0, 0.0, 1.0]), flat([0.0, 0.0, 25.0]));
    }

    #[test]
    fn wind_lowers_the_lattice_speed_only_as_needed() {
        let size = [4.0, 4.0, 4.0];
        let domain = |above: f64| {
            let mut d = fluidcraft_case::setup::Domain::part_lengths([1.0; 6]);
            d.unit = fluidcraft_case::setup::DomainUnit::Metres;
            d.z_min = 0.0;
            d.z_max = above;
            Some(d)
        };
        let o = |above: f64, faces: Option<TunnelFaces>| TunnelOpts { domain: domain(above), faces, ..Default::default() };
        assert_eq!(lattice_speed(&o(400.0, None), size), U_LAT);
        assert_eq!(lattice_speed(&o(400.0, Some(TunnelFaces::legacy(10.0))), size), U_LAT);
        assert_eq!(lattice_speed(&o(26.0, Some(windy_faces())), size), U_LAT);
        // 400 m: the wind there is more than twice the speed at 10 m
        let tall = lattice_speed(&o(396.0, Some(windy_faces())), size);
        let top = town_wind().speed(1.0, 400.0);
        assert!(top > 2.0);
        assert!((tall * top - WIND_PEAK_LAT).abs() < 1e-12, "{tall}");
    }

    /// A short run: downstream of the inlet, before the block, the flow still has the profile.
    #[test]
    fn a_tunnel_with_wind_keeps_it_downstream_of_the_inlet() {
        // a block of 4 m on the ground, far down a tunnel 30 m high
        let tris = stl::icosphere([0.0, 0.0, 2.0], 2.0, 2);
        let mut d = fluidcraft_case::setup::Domain::part_lengths([1.0; 6]);
        d.unit = fluidcraft_case::setup::DomainUnit::Metres;
        (d.x_min, d.x_max, d.y_min, d.y_max, d.z_min, d.z_max) = (30.0, 20.0, 6.0, 6.0, 0.0, 26.0);
        let o = TunnelOpts { cells: 4, speed: 10.0, collision: Collision::Cumulant, flow_throughs: 2.0, domain: Some(d), faces: Some(windy_faces()), ..Default::default() };
        let mut c = TunnelCase::new(TriMesh::new(tris), &o, false).unwrap();
        assert_eq!(c.u_lat, U_LAT);
        let n = c.total_steps;
        c.advance(n);
        let s = c.sim.levels();
        // grid origin: 30 m before the block's front (x = −2), ground at z = 0
        let floor = 0.5 * c.dx;
        for z in [6.5, 10.5, 20.5] {
            let u = s.sample_moments([-20.0, 0.0, z]).1[0] * 10.0 / c.u_lat;
            let want = town_wind().over(floor).speed(10.0, z);
            assert!((u / want - 1.0).abs() < 0.1, "z {z}: {u} m/s against {want}");
        }
    }

    /// The twelve triangles of a box from `lo` to `hi`.
    fn box_tris(lo: [f64; 3], hi: [f64; 3]) -> Vec<[crate::geometry::V3; 3]> {
        let v = |i: usize| [0, 1, 2].map(|a| if i & (1 << a) == 0 { lo[a] } else { hi[a] });
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        quads.iter().flat_map(|q| [[v(q[0]), v(q[1]), v(q[2])], [v(q[0]), v(q[2]), v(q[3])]]).collect()
    }

    /// A grid is turned down when it takes more memory than there is, with one that fits; the count
    /// holds for a grid no number of cells can count.
    #[test]
    fn a_grid_too_large_for_the_memory_is_told_with_one_that_fits() {
        let size = [1.0; 3];
        let o = TunnelOpts { cells: 600, ..Default::default() };
        let left = Left { ram: 8_000_000_000, all: 12_000_000_000 };
        let takes = |cells: usize| memory_of(cells_in(layout(size, cells, None, None).0), &o);
        let (fit, words) = memory_problem(size, &o, left).unwrap();
        assert_eq!(fit, Fit::No);
        let most: usize = words.split("up to ").nth(1).and_then(|w| w.split(' ').next()).unwrap().parse().unwrap();
        assert!(takes(most) <= left.ram && takes(most + 1) > left.ram, "{words}");
        assert_eq!(memory_problem(size, &TunnelOpts { cells: most, ..o.clone() }, left), None);
        // (the mean of the flow would be too much for it, and the run goes without that)
        let averages = TunnelOpts { cells: most, means: Some(MeansFrom::Settled), ..o.clone() };
        assert_eq!(memory_problem(size, &averages, left), None);
        let cells = cells_in(layout(size, most, None, None).0);
        assert_eq!([Some(left), Some(Left { ram: 11_000_000_000, ..left }), None].map(|left| room_beside_the_grid(cells, &averages, left)), [false, true, true]);
        // a little more: only with the disk
        assert_eq!(memory_problem(size, &TunnelOpts { cells: most + 1, ..o.clone() }, left).unwrap().0, Fit::Swap);
        // refinement has the same cells across in far fewer
        let refined = TunnelOpts { cells: 128, refinement: RefineOpts { mode: RefineMode::Fixed, levels: 3, ..Default::default() }, ..o.clone() };
        assert!(takes(128) > left.all && memory_problem(size, &refined, left).is_none());
        for cells in [1 << 40, usize::MAX] {
            assert_eq!(memory_problem(size, &TunnelOpts { cells, ..o.clone() }, left).unwrap().0, Fit::No);
        }
        // a wire a hundred thousand times as long as it is thick
        let (_, words) = memory_problem([1e5, 1.0, 1.0], &TunnelOpts { cells: 64, ..o }, left).unwrap();
        assert!(words.contains("a shorter part or a smaller domain"), "{words}");
    }

    /// A box with one of its faces missing is the same body to the flow: the same solid cells, and
    /// walls as far away, also over the missing face but for some at its rim.
    #[test]
    fn a_box_without_a_face_has_the_walls_of_the_whole_box() {
        // (a cube with an even number of cells across has every wall halfway between them, where a missing face changes nothing)
        let whole = box_tris([-0.5; 3], [0.42, 0.5, 0.45]);
        for cells in [8, 9] {
            let o = TunnelOpts { cells, speed: 10.0, ..Default::default() };
            // whether each cell is solid and, along every link of it, how far the wall is
            let walls = |tris: &[[crate::geometry::V3; 3]]| {
                let mut c = TunnelCase::new(TriMesh::new(tris.to_vec()), &o, false).unwrap();
                let s = &c.sim.levels().levels[0].solver;
                let q: Vec<_> = s.bnd.iter().map(|&b| s.qs.get(b as usize).copied()).collect();
                (s.flags.iter().map(|&f| crate::solver::is_solid(f)).collect::<Vec<_>>(), q)
            };
            let (solid, q) = walls(&whole);
            for face in 0..6 {
                let open: Vec<_> = whole.iter().enumerate().filter(|(t, _)| t / 2 != face).map(|(_, t)| *t).collect();
                let (s, r) = walls(&open);
                let other = s.iter().zip(&solid).filter(|(a, b)| a != b).count();
                assert_eq!(other, 0, "{cells} cells across, face {face}: other solid cells");
                let (mut links, mut off) = (0, 0);
                for (a, b) in q.iter().zip(&r).zip(&solid).filter(|(_, solid)| !**solid).filter_map(|((a, b), _)| Some((a.as_ref()?, b.as_ref()?))) {
                    links += a.iter().filter(|&&a| a != 0.5).count();
                    off += a.iter().zip(b).filter(|(a, b)| (*a - *b).abs() > 0.05).count();
                }
                assert!(links > 800 && off * 25 < links, "{cells} cells across, face {face}: {off} of {links} walls are elsewhere");
            }
        }
    }

    /// Over ground that takes no friction off it (what a rough ground is to the lattice
    /// solver), the wind arrives at a building 300 m from the inlet as it came in: the inlet's
    /// damping layer does not smear its shear, and the ground is the domain's z_min, with the
    /// building standing on it.
    #[test]
    fn a_wind_keeps_its_profile_over_a_long_way_in() {
        let mut d = fluidcraft_case::setup::Domain::part_lengths([1.0; 6]);
        d.unit = fluidcraft_case::setup::DomainUnit::Metres;
        (d.x_min, d.x_max, d.y_min, d.y_max, d.z_min, d.z_max) = (300.0, 40.0, 8.0, 8.0, 0.0, 92.0);
        let wind = fluidcraft_case::wind::WindProfile { reference_height: 10.0, roughness_length: 1.0, ground: None, gusts: None };
        let mut f = windy_faces();
        f.kinds[2][0] = Face::Symmetry;
        f.wind[0][0] = Some(wind);
        f.free_wind = Some(wind);
        let o = TunnelOpts { cells: 8, speed: 10.0, collision: Collision::Cumulant, flow_throughs: 3.0, domain: Some(d), faces: Some(f), ..Default::default() };
        let mut c = TunnelCase::new(TriMesh::new(box_tris([0.0, -16.0, 0.0], [8.0, 16.0, 8.0])), &o, false).unwrap();
        let n = c.total_steps;
        c.advance(n);
        let s = c.sim.levels();
        let ground = fluidcraft_case::wind::WindProfile { ground: Some(0.0), ..wind };
        for z in [6.0, 10.0, 22.0, 50.0] {
            let u = s.sample_moments([-40.0, 0.0, z]).1[0] * 10.0 / c.u_lat;
            let want = ground.speed(10.0, z);
            assert!((u / want - 1.0).abs() < 0.15, "z {z}: {u} m/s against {want}");
        }
        // no gap under the building: the first cells above the ground in its footprint are solid
        let solver = &s.levels[0].solver;
        let g = solver.grid;
        let under = (0..g.n()).find(|&i| {
            let [x, y, z] = g.coords3(i);
            let p = g.center(x, y, z);
            z == 0 && (p[0] - 4.0).abs() < 2.1 && p[1].abs() < 2.1
        });
        let i = under.expect("a cell under the building");
        assert!(crate::solver::is_solid(solver.flags[i]), "a gap under the building at {:?}", g.coords3(i));
    }

    /// The mesh view marks the damping layers the run has: none where the wind comes in.
    #[test]
    fn the_mesh_view_shows_no_damping_layer_where_the_wind_comes_in() {
        let mut d = fluidcraft_case::setup::Domain::part_lengths([1.0; 6]);
        d.unit = fluidcraft_case::setup::DomainUnit::Metres;
        (d.x_min, d.x_max, d.y_min, d.y_max, d.z_min, d.z_max) = (100.0, 100.0, 8.0, 8.0, 0.0, 92.0);
        let o = TunnelOpts { cells: 8, speed: 10.0, collision: Collision::Cumulant, domain: Some(d), faces: Some(windy_faces()), ..Default::default() };
        let m = lattice_mesh(TriMesh::new(box_tris([0.0, -16.0, 0.0], [8.0, 16.0, 8.0])), &o).unwrap();
        let damped = |x: usize| (0..m.grid.n()).any(|i| m.grid.coords3(i)[0] == x && u16::from(m.kind[i]) == crate::meshview::lbm_kind::SPONGE);
        assert!(!damped(1), "a damping layer at the inlet");
        assert!(damped(m.grid.dims()[0] - 3), "none at the outlet");
    }

    #[cfg(feature = "gpu")]
    #[test]
    fn wind_on_the_gpu_matches_the_cpu() {
        let tris = stl::icosphere([0.0, 0.0, 2.0], 2.0, 2);
        let mut d = fluidcraft_case::setup::Domain::part_lengths([1.0; 6]);
        d.unit = fluidcraft_case::setup::DomainUnit::Metres;
        (d.x_min, d.x_max, d.y_min, d.y_max, d.z_min, d.z_max) = (8.0, 12.0, 6.0, 6.0, 0.0, 10.0);
        let o = TunnelOpts { cells: 4, speed: 10.0, collision: Collision::Cumulant, domain: Some(d), faces: Some(windy_faces()), ..Default::default() };
        let run = |gpu: bool| {
            let mut c = TunnelCase::new(TriMesh::new(tris.clone()), &o, gpu).unwrap();
            c.advance(100).force
        };
        let (cpu, gpu) = (run(false), run(true));
        assert!(cpu[0] > 0.0, "{cpu:?}");
        assert!((0..3).all(|a| (gpu[a] - cpu[a]).abs() < 0.02 * cpu[0]), "GPU {gpu:?} against CPU {cpu:?}");
    }

    /// Refined tunnel on the GPU: live pictures read only the plane cells of each level and
    /// match a picture drawn from the whole downloaded field.
    #[cfg(feature = "gpu")]
    #[test]
    fn refined_tunnel_on_the_gpu() {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 2, wake: 1.0, ..Default::default() };
        let o = TunnelOpts { cells: 16, flow_throughs: 0.05, refinement, ..Default::default() };
        let mut c = TunnelCase::new(TriMesh::new(tris), &o, true).unwrap();
        assert!(c.sim.is_gpu());
        assert_eq!(c.submit(6, Planes { xy: true, xz: true }), 6);
        let (s, pics, _) = c.collect(1).unwrap();
        assert!(s.force[0] > 0.0 && s.force.iter().all(|v| v.is_finite()), "{:?}", s.force);
        let live = pics.xy.unwrap();
        let full = c.speed_slice_xy(1);
        assert_eq!((live.w, live.h), (full.w, full.h));
        assert_eq!(live.rgb, full.rgb, "live picture differs from the downloaded field");
        assert!(pics.xz.is_some());
    }

    /// ε from the strain rate: a uniform shear u = (γ y, 0, 0) has S:S = γ²/2, so ε = ν γ².
    #[test]
    fn resolution_fields_of_a_shear_flow() {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 1, wake: 1.0, ..Default::default() };
        let o = TunnelOpts { cells: 8, flow_throughs: 0.05, refinement, ..Default::default() };
        let mut c = TunnelCase::new(TriMesh::new(tris), &o, false).unwrap();
        let gamma = 1e-3; // per lattice cell of the coarsest level, in lattice velocity
        let dx0 = c.dx;
        let f = {
            let (dx, dt) = (c.dx, c.dt);
            let mut r2 = crate::refine::Refined::single(crate::solver::Solver::new(Setup {
                collision: Collision::Trt,
                grid: Grid::new([12, 12, 12], [0.0; 3], dx),
                faces: [[Face::Periodic; 2]; 3],
                nu: 0.01,
                smagorinsky: None,
                obstacles: vec![],
                velocity: Box::new(|_| [0.0; 3]),
                ramp_steps: 0,
                incompressible: true,
                sponge: None,
                precision: Default::default(),
            }));
            r2.set_equilibrium(|p| (1.0, [gamma * p[1] / dx0, 0.0, 0.0]));
            r2.resolution_fields(dx, dt)
        };
        // lattice ε = ν γ², in m²/s³: × dx²/dt³
        let want = 0.01 * gamma * gamma * c.dx * c.dx / c.dt.powi(3);
        let n = f.eps.len();
        assert_eq!(n, 12 * 12 * 12);
        // interior cells (the periodic wrap breaks the linear profile at the y edges)
        let inner: Vec<f64> = f.eps.iter().enumerate().filter(|(i, _)| (2..10).contains(&((i / 12) % 12))).map(|(_, &e)| e).collect();
        assert!(inner.iter().all(|e| (e / want - 1.0).abs() < 1e-3), "eps {} want {want}", inner[0]);
        // the tunnel's own fields: every fluid cell once, finer cells finer
        let t = c.resolution_fields();
        assert_eq!(t.dx.len(), t.eps.len());
        assert!(t.level.iter().any(|&l| l == 1) && t.level.iter().any(|&l| l == 0));
        assert!((t.wall_dx - c.dx / 2.0).abs() < 1e-12);
        assert!(t.eps.iter().all(|e| e.is_finite() && *e >= 0.0));
    }

    #[test]
    fn mesh_preview_matches_the_solver_grid() {
        use crate::meshview::{lbm_kind, MeshDisplay};
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let o = TunnelOpts { cells: 8, flow_throughs: 0.05, ..Default::default() };
        let m = lattice_mesh(TriMesh::new(tris.clone()), &o).unwrap();
        let mut c = TunnelCase::new(TriMesh::new(tris), &o, false).unwrap();
        assert_eq!(m.grid.dims(), c.dims);
        let n = m.counts();
        assert_eq!(n[lbm_kind::PART as usize], c.sim.state().body_cells());
    }

    /// With local refinement the mesh preview shows every level: the boxes the solver uses,
    /// finer cells around the part, and the part voxelised on the finest level.
    #[test]
    fn mesh_preview_shows_the_refinement_levels() {
        use crate::meshview::{lbm_kind, MeshDisplay};
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let refinement = RefineOpts { mode: RefineMode::Fixed, levels: 2, wake: 1.0, ..Default::default() };
        let o = TunnelOpts { cells: 16, flow_throughs: 0.05, refinement, ..Default::default() };
        let m = lattice_mesh(TriMesh::new(tris.clone()), &o).unwrap();
        let mut c = TunnelCase::new(TriMesh::new(tris), &o, false).unwrap();
        assert_eq!(m.levels(), 3);
        let r = c.sim.levels();
        for (l, lv) in r.levels.iter().enumerate() {
            let g = if l == 0 { m.grid } else { m.finer[l - 1].grid };
            assert_eq!(g.dims(), lv.solver.grid.dims(), "level {l}");
            assert!((0..3).all(|a| (g.origin[a] - lv.solver.grid.origin[a]).abs() < 1e-9), "level {l}");
        }
        let n = m.counts();
        assert_eq!(n[lbm_kind::PART as usize], r.finest().body_cells());
        assert_eq!(n.iter().sum::<usize>(), r.cells().0);
        // the mid plane through the part: coarse cells outside, the finest cells at the part
        let s = m.section(2, 0.0);
        let sizes: Vec<(u16, f32)> = s.polys.iter().map(|p| (p.kind, (s.points(p)[1][0] - s.points(p)[0][0]).abs())).collect();
        let dx = c.dx as f32;
        assert!(sizes.iter().any(|&(_, w)| (w - dx).abs() < 1e-4 * dx), "no coarse cells");
        assert!(sizes.iter().any(|&(k, w)| k == lbm_kind::FINE + 1 && (w - dx / 4.0).abs() < 1e-4 * dx), "no finest fluid cells");
        assert!(sizes.iter().any(|&(k, _)| k == lbm_kind::PART));
        // the plane is tiled once: total area = the tunnel's cross-section
        let area: f64 = s.polys.iter().map(|p| {
            let v = s.points(p);
            ((v[1][0] - v[0][0]) * (v[2][1] - v[1][1])).abs() as f64
        }).sum();
        let (lo, hi) = m.bounds();
        let want = (hi[0] - lo[0]) * (hi[1] - lo[1]);
        assert!((area / want - 1.0).abs() < 1e-4, "section area {area} against {want}");
    }

    /// The sphere of the other tunnel tests in two named surfaces of the part "Part": its front (x < 0) and its back.
    fn named_ball() -> TriMesh {
        let tris = stl::icosphere([0.0; 3], 0.5, 2);
        let group = tris.iter().map(|t| u32::from(t.iter().map(|p| p[0]).sum::<f64>() >= 0.0)).collect();
        TriMesh::new(tris).with_groups(group, vec!["Part/Front".into(), "Part/Back".into()])
    }

    fn drag_on(surfaces: &[&str]) -> crate::case::SurfaceLoadSpec {
        crate::case::SurfaceLoadSpec { surfaces: surfaces.iter().map(|s| s.to_string()).collect(), load: crate::case::LoadKind::Force { direction: [1.0, 0.0, 0.0] } }
    }

    /// A report on named surfaces has the force on those surfaces from every chunk: the surfaces add up to the
    /// force on the whole part, a moment is taken about the origin like the part's, a pattern no surface matches
    /// is NaN, and a case with no such report gets nothing.
    #[test]
    fn surface_reports_fill_loads() {
        use crate::case::{LoadKind, SurfaceLoadSpec};
        let (front, back, all, typo) = (drag_on(&["Part/Front"]), drag_on(&["Part/Back"]), drag_on(&["Part/*"]), drag_on(&["Typo/*"]));
        let yaw = SurfaceLoadSpec { surfaces: vec!["Part/*".into()], load: LoadKind::Moment { axis: [0.0, 0.0, 1.0], about: [0.0; 3] } };
        let specs = vec![front.clone(), back.clone(), all.clone(), typo.clone(), yaw.clone()];
        for levels in [0, 1] {
            let refinement = RefineOpts { mode: RefineMode::Fixed, levels, wake: 1.0, ..Default::default() };
            let o = TunnelOpts { cells: 8, flow_throughs: 0.05, refinement, ..Default::default() };

            // without reports: nothing in the sample
            let mut plain = TunnelCase::new(named_ball(), &o, false).unwrap();
            assert!(plain.advance(5).loads.iter().all(|(k, _)| *k == 0), "{levels} refinement levels");

            let mut c = TunnelCase::new(named_ball(), &o, false).unwrap();
            assert_eq!(c.surface_names(), ["Part/Front".to_string(), "Part/Back".to_string()]);
            c.set_surface_reports(specs.clone());
            let s = c.advance(20);
            let (unplaced, n_links) = c.unassigned_links();
            assert!(n_links > 50, "{n_links} wall links");
            assert_eq!(unplaced, 0, "every link of a sphere crosses one of its triangles");
            let v = |spec: &SurfaceLoadSpec| s.load(spec.key());
            let (f, b, a) = (v(&front), v(&back), v(&all));
            let why = format!("{levels} refinement levels: front {f}, back {b}, all {a}, force {:?}", s.force);
            assert!(f.is_finite() && b.is_finite() && f.abs() > 0.0 && b.abs() > 0.0, "{why}");
            assert!((f + b - a).abs() <= 1e-12 * (f.abs() + b.abs() + a.abs()), "the halves add up to the whole: {why}");
            // the whole part's force from the surfaces: within the single-precision rounding of each link
            let tol = 1e-8 * n_links as f64 * c.force_scale;
            assert!((a - s.force[0]).abs() <= tol, "the surfaces add up to the force on the part (within {tol:e} N): {why}");
            assert!(s.force[0] > 0.0);
            println!("surface reports, {levels} refinement levels: {n_links} links, drag {:.5e} N = front {f:.5e} + back {b:.5e}, surfaces {a:.5e}, off by {:.1e} N (allowed {tol:.1e})", s.force[0], (a - s.force[0]).abs());
            // the moment about the origin, from the same rows (a lever of at most a dozen cells)
            let tol_m = tol * 12.0 * c.sim.levels_cached().finest_dx();
            let (m, m_whole) = (v(&yaw), yaw.of_total(s.force, s.moment));
            assert!(m.is_finite() && (m - m_whole).abs() <= tol_m, "moment {m} against the part's {m_whole} (within {tol_m:e} N m)");
            assert!(v(&typo).is_nan(), "a pattern no surface matches has no value: {}", v(&typo));
            // the next chunk fills them too, and clearing the reports clears them
            assert!(c.advance(5).load(all.key()).is_finite());
            c.set_surface_reports(vec![]);
            assert!(c.advance(5).loads.iter().all(|(k, _)| *k == 0));
        }

        // the simplified run that initialises another case measures nothing per surface; the full case does
        let mut o = TunnelOpts { cells: 16, flow_throughs: 0.05, ..Default::default() };
        o.init.mode = InitMode::Precursor;
        o.init.precursor.flow_throughs = 0.05;
        let pre = TunnelCase::precursor(named_ball(), &o, false).unwrap().unwrap();
        assert!(pre.surface_names().is_empty());
        assert_eq!(pre.unassigned_links().1, 0, "no table of wall links");
        let full = TunnelCase::from_precursor(named_ball(), &o, false, pre).unwrap();
        assert_eq!(full.surface_names().len(), 2);
        assert!(full.unassigned_links().1 > 0);
    }

    /// The same reports from a run on the GPU, on one level and with a refinement level: the surfaces add up
    /// to the GPU's force on the part, and each value is the CPU's to single-precision round-off.
    #[cfg(feature = "gpu")]
    #[test]
    fn surface_reports_fill_loads_on_the_gpu() {
        use crate::case::{LoadKind, SurfaceLoadSpec};
        match crate::preflight::gpu_info() {
            Ok(g) => println!("surface reports gpu: adapter {}", g.name),
            Err(e) => {
                eprintln!("skipped: no GPU adapter ({e})");
                return;
            }
        }
        let (front, back, all, typo) = (drag_on(&["Part/Front"]), drag_on(&["Part/Back"]), drag_on(&["Part/*"]), drag_on(&["Typo/*"]));
        let yaw = SurfaceLoadSpec { surfaces: vec!["Part/*".into()], load: LoadKind::Moment { axis: [0.0, 0.0, 1.0], about: [0.0; 3] } };
        let specs = vec![front.clone(), back.clone(), all.clone(), typo.clone(), yaw.clone()];
        for levels in [0, 1] {
            let refinement = RefineOpts { mode: RefineMode::Fixed, levels, wake: 1.0, ..Default::default() };
            let o = TunnelOpts { cells: 8, flow_throughs: 0.05, refinement, ..Default::default() };
            let mut plain = TunnelCase::new(named_ball(), &o, true).unwrap();
            assert!(plain.advance(5).loads.iter().all(|(k, _)| *k == 0), "{levels} refinement levels");

            let mut cpu = TunnelCase::new(named_ball(), &o, false).unwrap();
            let mut c = TunnelCase::new(named_ball(), &o, true).unwrap();
            assert!(c.sim.is_gpu() && c.sim.device_name().starts_with("GPU"), "runs on {}", c.sim.device_name());
            assert_eq!(c.surface_names(), ["Part/Front".to_string(), "Part/Back".to_string()]);
            cpu.set_surface_reports(specs.clone());
            c.set_surface_reports(specs.clone());
            let (want, s) = (cpu.advance(20), c.advance(20));
            let v = |spec: &SurfaceLoadSpec| s.load(spec.key());
            let (f, b, a) = (v(&front), v(&back), v(&all));
            let why = format!("{levels} refinement levels: front {f}, back {b}, all {a}, force {:?}", s.force);
            assert!(f.is_finite() && b.is_finite() && f.abs() > 0.0 && b.abs() > 0.0, "{why}");
            assert!((f + b - a).abs() <= 1e-12 * (f.abs() + b.abs() + a.abs()), "the halves add up to the whole: {why}");
            let size = (s.force[0] * s.force[0] + s.force[1] * s.force[1] + s.force[2] * s.force[2]).sqrt();
            let tol = 1e-4 * size;
            assert!(s.force[0] > 0.0 && (a - s.force[0]).abs() <= tol, "the surfaces add up to the force on the part (within {tol:e} N): {why}");
            for (spec, name) in [(&front, "front"), (&back, "back"), (&all, "all")] {
                let (g, w) = (v(spec), want.load(spec.key()));
                assert!((g - w).abs() <= tol, "{levels} refinement levels, {name}: {g} N on the GPU, {w} N on the CPU");
            }
            // the moment about the origin, from the same rows (a lever of at most a dozen cells)
            let tol_m = tol * 12.0 * c.sim.levels_cached().finest_dx();
            let (m, m_whole) = (v(&yaw), yaw.of_total(s.force, s.moment));
            assert!(m.is_finite() && (m - m_whole).abs() <= tol_m, "moment {m} against the part's {m_whole} (within {tol_m:e} N m)");
            assert!((m - want.load(yaw.key())).abs() <= tol_m, "moment {m} on the GPU, {} on the CPU", want.load(yaw.key()));
            println!(
                "surface reports gpu, {levels} refinement levels on {}: drag {:.5e} N = front {f:.5e} + back {b:.5e}, surfaces {a:.5e} (CPU {:.5e}), off by {:.1e} N (allowed {tol:.1e})",
                c.sim.device_name(),
                s.force[0],
                want.load(all.key()),
                (a - s.force[0]).abs()
            );
            assert!(v(&typo).is_nan(), "a pattern no surface matches has no value: {}", v(&typo));
            // the next chunk fills them too, and clearing the reports clears them
            assert!(c.advance(5).load(all.key()).is_finite());
            c.set_surface_reports(vec![]);
            assert!(c.advance(5).loads.iter().all(|(k, _)| *k == 0));
        }
    }

    /// An STL file in named solids gives the surfaces the setup's part names, `<part>/<solid>`, with the
    /// triangles in the order the part is read; any other file is one surface.
    #[test]
    fn stl_solids_name_the_surfaces() {
        let dir = std::env::temp_dir().join(format!("fluidcraft-surface-stl-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let tris = stl::icosphere([0.0; 3], 0.5, 1);
        let (front, back): (Vec<_>, Vec<_>) = tris.iter().copied().partition(|t| t.iter().map(|p| p[0]).sum::<f64>() < 0.0);
        let (n_front, n_back) = (front.len(), back.len());
        assert!(n_front > 0 && n_back > 0);
        let named = dir.join("named.stl");
        let mut text = String::new();
        for (name, part) in [("Front end", &front), ("back", &back)] {
            text += &format!("solid {name}\n");
            for t in part.iter() {
                text += "facet normal 0 0 0\nouter loop\n";
                for p in t {
                    text += &format!("vertex {} {} {}\n", p[0], p[1], p[2]);
                }
                text += "endloop\nendfacet\n";
            }
            text += &format!("endsolid {name}\n");
        }
        fs::write(&named, text).unwrap();
        let o = TunnelOpts { stl: named.clone(), ..Default::default() };
        let surfaces = ["Front_end".to_string(), "back".to_string()];

        // the setup's surfaces: the solids' names, one word each
        let s = read_surface(&o, Some(("Ball", &surfaces))).unwrap();
        assert_eq!(s.groups, ["Ball/Front_end", "Ball/back"]);
        assert_eq!(s.tris, read_part(&o).unwrap(), "the triangles come in the order of the part");
        assert_eq!(s.tri_group.len(), n_front + n_back);
        assert!(s.tri_group[..n_front].iter().all(|&g| g == 0) && s.tri_group[n_front..].iter().all(|&g| g == 1));
        assert_eq!(s.group_sizes(), [n_front, n_back]);

        // a setup that names other surfaces, or one, or none: the whole part in one
        for (plain, want) in [
            (Some(("Ball", &["x".to_string(), "y".to_string()][..])), "Ball/x"),
            (Some(("Ball", &["Front_end".to_string()][..])), "Ball/Front_end"),
            (Some(("Ball", &[][..])), "Ball/surface"),
            (None, "Part/surface"),
        ] {
            let s = read_surface(&o, plain).unwrap();
            assert_eq!(s.groups, [want], "{plain:?}");
            assert_eq!(s.tris, read_part(&o).unwrap());
            assert!(s.tri_group.iter().all(|&g| g == 0) && s.tri_group.len() == n_front + n_back);
        }

        // a binary file has no solids to name
        let binary = dir.join("binary.stl");
        stl::write_stl(&binary, &tris).unwrap();
        let o = TunnelOpts { stl: binary, ..Default::default() };
        let s = read_surface(&o, Some(("Ball", &surfaces))).unwrap();
        assert_eq!(s.groups, ["Ball/Front_end"]);
        assert_eq!(s.tris.len(), tris.len());

        // a case's parts give their own groups, in the units of the file the tunnel scales
        let part = crate::parts::Part { name: "Crate".into(), source: crate::parts::PartSource::Box { size: [1.0, 2.0, 3.0] }, placement: Default::default(), surface_ops: vec![], feature_angle: crate::parts::auto_feature_angle() };
        let o = TunnelOpts { parts: vec![part], scale: 0.001, ..Default::default() };
        let s = read_surface(&o, None).unwrap();
        assert!(s.groups.len() > 1 && s.groups.iter().all(|g| g.starts_with("Crate/")), "{:?}", s.groups);
        assert_eq!(s.tris, read_part(&o).unwrap());
        let hi = s.tris.iter().flatten().map(|v| v[2]).fold(f64::MIN, f64::max);
        assert!((hi - 1500.0).abs() < 1e-9, "a box 3 m high, in millimetres: {hi}");
        let _ = fs::remove_dir_all(&dir);
    }

    /// The laminar precursor keeps its stability floor when the wind lowers the lattice speed.
    #[test]
    fn a_precursor_with_wind_stays_stable() {
        let mut d = fluidcraft_case::setup::Domain::part_lengths([1.0; 6]);
        d.unit = fluidcraft_case::setup::DomainUnit::Metres;
        (d.x_min, d.x_max, d.y_min, d.y_max, d.z_min, d.z_max) = (8.0, 8.0, 4.0, 4.0, 0.0, 396.0);
        let mut o = TunnelOpts { cells: 4, speed: 10.0, domain: Some(d), faces: Some(windy_faces()), ..Default::default() };
        o.init.mode = InitMode::Precursor;
        o.init.precursor.max_reynolds = 1e9;
        let pre = TunnelCase::precursor_setup(TriMesh::new(stl::icosphere([0.0, 0.0, 2.0], 2.0, 2)), &o, false).unwrap().expect("a precursor");
        assert!(pre.u_lat < U_LAT, "{}", pre.u_lat);
        assert!(pre.tau >= PRECURSOR_MIN_TAU - 1e-6, "{}", pre.tau);
    }

    /// The reports after one that is split by surface keep their own values in the file of forces
    /// and in what the run ends with, though the run also has a value for each of its surfaces.
    #[test]
    fn reports_after_one_split_by_surface_are_their_own() {
        use crate::case::{Case, Report, ReportKind, SolverMethod};
        let out = std::env::temp_dir().join(format!("fluidcraft-split-by-surface-{}", std::process::id()));
        let part = crate::parts::Part {
            name: "Crate".into(),
            source: crate::parts::PartSource::Box { size: [1.0; 3] },
            placement: Default::default(),
            surface_ops: vec![],
            feature_angle: crate::parts::auto_feature_angle(),
        };
        let mut c = Case::from_tunnel(TunnelOpts { parts: vec![part], cells: 8, flow_throughs: 0.05, out: out.clone(), ..Default::default() });
        if let SolverMethod::Lbm { gpu, .. } = &mut c.solver.method {
            *gpu = false;
        }
        let x = [1.0, 0.0, 0.0];
        let split = Report { per_surface: true, ..Report::force("Drag by surface", x) };
        let mean = ReportKind::Statistic { of: "Drag".into(), statistic: crate::reports::SampleStat::Mean, window: Default::default(), unit: "N".into() };
        c.reports = [split, Report::force("Drag", x), Report::new("Mean drag", mean)].into_iter().collect();
        assert!(c.breakdown_surfaces(c.reports.get(0).unwrap()).len() > 1, "{:?}", c.report_surfaces());
        let r = run_from(&c, None).unwrap();
        let v = |n: &str| r.reports.iter().find(|x| x.0 == n).unwrap().1;
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-5 * b.abs();
        assert!(r.force[0] != 0.0 && close(v("Drag"), r.force[0]), "{:?} against a drag of {}", r.reports, r.force[0]);
        // the statistic comes from every sample so far: at the first, the drag itself
        let csv = fs::read_to_string(out.join("forces.csv")).unwrap();
        let mut lines = csv.lines().map(|l| l.split(',').collect::<Vec<_>>());
        let (head, first) = (lines.next().unwrap(), lines.next().unwrap());
        let at = |n: &str| first[head.iter().position(|h| *h == n).unwrap()].parse::<f64>().unwrap();
        assert!(close(at("Mean drag"), at("Drag")), "{head:?} {first:?}");
        let _ = fs::remove_dir_all(&out);
    }

    /// A run from the command line has a part that is placed in a frame where the frame puts it.
    #[test]
    fn a_part_in_a_frame_runs_where_the_frame_puts_it() {
        use crate::parts::{Part, PartSource, Placement};
        use fluidcraft_case::setup::Frame;
        let out = std::env::temp_dir().join(format!("fluidcraft-part-in-a-frame-{}", std::process::id()));
        let at = |name: &str, translate: [f64; 3], frame: Option<&str>| Part {
            name: name.into(),
            source: PartSource::Box { size: [1.0; 3] },
            placement: Placement { translate, frame: frame.map(str::to_string), ..Default::default() },
            surface_ops: vec![],
            feature_angle: crate::parts::auto_feature_angle(),
        };
        let force = |second: Part| {
            let o = TunnelOpts { parts: vec![at("First", [0.0; 3], None), second], cells: 6, flow_throughs: 0.02, out: out.clone(), ..Default::default() };
            let mut c = crate::case::Case::from_tunnel(o);
            if let crate::case::SolverMethod::Lbm { gpu, .. } = &mut c.solver.method {
                *gpu = false;
            }
            c.setup.frames.0.push(Frame { name: "Site".into(), origin: [2.0, 0.0, 0.0], x: [0.0, 1.0, 0.0], ..Frame::lab() });
            run_from(&c, None).unwrap().force
        };
        // the frame's x axis is the y axis of the tunnel
        let (framed, lab) = (force(at("Second", [0.5, 0.0, 0.0], Some("Site"))), force(at("Second", [2.0, 0.5, 0.0], None)));
        assert!(lab[0] > 0.0 && (0..3).all(|a| (framed[a] - lab[a]).abs() <= 1e-9 * lab[0]), "{framed:?} against {lab:?}");
        let _ = fs::remove_dir_all(&out);
    }
}
